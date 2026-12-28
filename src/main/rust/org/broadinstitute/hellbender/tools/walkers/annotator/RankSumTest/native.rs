//! Rank-sum annotations on retained local-assembly reads.
#![allow(non_snake_case)]
use crate::{
    allele_likelihoods_native::bestAllelesBreakingTies,
    annotation_utils_native::formatThreeDecimals,
    base_quality_rank_sum_test,
    failure::HtsResult,
    gatk_vcf_constants::{BASE_QUAL_RANK_SUM_KEY, MAP_QUAL_RANK_SUM_KEY, READ_POS_RANK_SUM_KEY},
    likelihood_matrix::LikelihoodMatrix,
    mann_whitney_u::native::testFirstDominates,
    read_pos_rank_sum_test::native as read_pos,
    variant_annotator_engine_native::reads::{AnnotationRead, ReadEvidence},
    variant_walker_base_native::internal,
};
use ruhtsjdk::htsjdk::variant::variantcontext::VariantContext;

#[derive(Clone, Copy)]
pub(crate) enum RankSumTest {
    BaseQuality,
    MappingQuality,
    ReadPosition,
}

#[derive(Clone, Copy)]
enum Group {
    Called(usize),
    // Ordinary ranks accept any reference, whereas allele-specific
    // values require an exact match to the called reference.
    OtherReference,
    Filtered,
}

/// These annotations use the original likelihood allele order, even if
/// the called VC contains a subset of the alleles. Resolve ties once per
/// site. The annotations still evaluate each element in Java order.
pub(crate) struct RankedReads<'a, R> {
    reads: Vec<(&'a R, Group)>,
}
impl<'a, R: AnnotationRead> RankedReads<'a, R> {
    pub(crate) fn new(vc: &VariantContext, evidence: &ReadEvidence<'a, R>) -> HtsResult<Self> {
        let mut reads = Vec::new();
        if !vc.getGenotypes().isEmpty() {
            Self::forEachInformative(vc, evidence, |read, group, _| reads.push((read, group)))?;
        }
        Ok(Self { reads })
    }

    pub(crate) fn forSite<'b>(
        cache: &'b mut Option<Self>,
        vc: &VariantContext,
        evidence: &ReadEvidence<'a, R>,
    ) -> HtsResult<&'b Self> {
        if cache.is_none() {
            *cache = Some(Self::new(vc, evidence)?);
        }
        Ok(cache.as_ref().expect("prepared rank sums"))
    }

    fn forEachInformative(
        vc: &VariantContext,
        evidence: &ReadEvidence<'a, R>,
        mut accept: impl FnMut(&'a R, Group, i32),
    ) -> HtsResult<()> {
        let alleles = evidence.likelihoods.alleles;
        let reference = alleles.iter().position(|a| a.isReference());
        // Resolve each likelihood allele against the emitted set once.
        // Keep filtered rows in the likelihood matrix for tie breaking.
        let mut small = [Group::Filtered; 8];
        let mut large;
        let groups = if alleles.len() <= small.len() {
            &mut small[..alleles.len()]
        } else {
            large = vec![Group::Filtered; alleles.len()];
            &mut large[..]
        };
        for (group, allele) in groups.iter_mut().zip(alleles) {
            *group = match usize::try_from(vc.getAlleleIndex(allele)) {
                Ok(i) => Group::Called(i),
                Err(_) if allele.isReference() => Group::OtherReference,
                Err(_) => Group::Filtered,
            };
        }
        for (&sample, likelihoods) in evidence.reads.iter().zip(evidence.likelihoods.matrices) {
            if alleles.len() != likelihoods.values.len() || sample.len() != likelihoods.evidenceCount {
                return Err(internal("allele likelihood matrix dimensions do not match evidence"));
            }
            let mut local: [&[f64]; 8] = [&[]; 8];
            let mut overflow;
            let rows = if alleles.len() <= local.len() {
                &mut local[..alleles.len()]
            } else {
                overflow = vec![&[][..]; alleles.len()];
                &mut overflow[..]
            };
            for (dest, row) in rows.iter_mut().zip(likelihoods.values) {
                *dest = row.get(..sample.len())
                    .ok_or_else(|| internal("missing allele likelihood column"))?;
            }
            let matrix = LikelihoodMatrix::new(rows, sample.len() as i32).map_err(internal)?;
            for (ba, read) in
                bestAllelesBreakingTies(matrix, reference, evidence.isNaturalLog).zip(sample)
            {
                if !ba.isInformative() {
                    continue;
                }
                let mq = read.getMappingQuality();
                // Zero fails RankSumTest.isUsableRead. Its contribution
                // to the initially positive-zero AS MQ sum is also zero.
                if matches!(mq, 0 | 255) {
                    continue;
                }
                let i = ba.allele.expect("an informative read has an allele");
                accept(read, groups[i], mq);
            }
        }
        Ok(())
    }

    /// An MQ-only request need not retain any reads. Reuse the called
    /// allele of each read when rank annotations also need the same site.
    pub(crate) fn forEachMappingQuality(
        vc: &VariantContext,
        evidence: &ReadEvidence<'a, R>,
        ranked: Option<&Self>,
        mut accept: impl FnMut(usize, i32),
    ) -> HtsResult<()> {
        if let Some(ranked) = ranked.filter(|_| !vc.getGenotypes().isEmpty()) {
            for &(read, group) in &ranked.reads {
                if let Group::Called(index) = group {
                    accept(index, read.getMappingQuality());
                }
            }
            Ok(())
        } else {
            Self::forEachInformative(vc, evidence, |_, group, mq| {
                if let Group::Called(index) = group {
                    accept(index, mq);
                }
            })
        }
    }

    fn forEachUsableValue(
        &self,
        vc: &VariantContext,
        test: RankSumTest,
        mut accept: impl FnMut(Group, f64),
    ) -> HtsResult<()> {
        for &(read, group) in &self.reads {
            let value = match test {
                RankSumTest::BaseQuality => {
                    base_quality_rank_sum_test::fromRead(read.alignment()?, vc)?
                }
                RankSumTest::MappingQuality => Some(f64::from(read.getMappingQuality())),
                RankSumTest::ReadPosition => {
                    let record = read.alignment()?;
                    if !read_pos::isUsableRead(record, vc)? {
                        continue;
                    }
                    read_pos::getReadPosition(record, vc)?
                }
            };
            if let Some(x) = value {
                if x == f64::NEG_INFINITY {
                    continue;
                }
                // The read accessor may fail before the original
                // membership check discards an uncalled allele.
                accept(group, x);
            }
        }
        Ok(())
    }

    pub(crate) fn forEachAlleleValue(
        &self,
        vc: &VariantContext,
        test: RankSumTest,
        mut accept: impl FnMut(usize, f64),
    ) -> HtsResult<()> {
        self.forEachUsableValue(vc, test, |group, x| {
            if let Group::Called(index) = group {
                accept(index, x);
            }
        })
    }

    fn fillQualsFromLikelihood(
        &self,
        vc: &VariantContext,
        test: RankSumTest,
    ) -> HtsResult<(Vec<f64>, Vec<f64>)> {
        let (mut reference, mut alternate) = (Vec::new(), Vec::new());
        self.forEachUsableValue(vc, test, |group, x| match group {
            Group::Called(0) | Group::OtherReference => reference.push(x),
            Group::Called(_) => alternate.push(x),
            Group::Filtered => {}
        })?;
        Ok((reference, alternate))
    }

    pub(crate) fn annotate(
        &self,
        vc: &VariantContext,
        test: RankSumTest,
    ) -> HtsResult<Option<(&'static str, String)>> {
        let (mut reference, mut alternate) = self.fillQualsFromLikelihood(vc, test)?;
        if reference.is_empty() || alternate.is_empty() {
            return Ok(None);
        }
        let z = testFirstDominates(&mut alternate, &mut reference).z;
        let key = match test {
            RankSumTest::BaseQuality => BASE_QUAL_RANK_SUM_KEY,
            RankSumTest::MappingQuality => MAP_QUAL_RANK_SUM_KEY,
            RankSumTest::ReadPosition => READ_POS_RANK_SUM_KEY,
        };
        Ok((!z.is_nan()).then(|| (key, formatThreeDecimals(z))))
    }
}
