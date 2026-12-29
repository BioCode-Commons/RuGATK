//! Rank-sum annotations on retained local-assembly reads.
#![allow(non_snake_case)]
use crate::{
    allele_likelihoods_native::bestAllelesBreakingTies,
    annotation_utils_native::formatThreeDecimals,
    base_quality_rank_sum_test,
    failure::HtsResult,
    gatk_vcf_constants::{BASE_QUAL_RANK_SUM_KEY, READ_POS_RANK_SUM_KEY},
    likelihood_matrix::LikelihoodMatrix,
    mann_whitney_u::native::testFirstDominates,
    read_pos_rank_sum_test::native as read_pos,
    variant_annotator_engine_native::reads::{AnnotationRead, ReadEvidence},
    variant_walker_base_native::internal,
};
use ruhtsjdk::htsjdk::variant::variantcontext::VariantContext;

#[path = "MappingQualityRankSumTest.rs"]
mod mapping_quality;

#[derive(Clone, Copy)]
pub(crate) enum RankSumTest {
    BaseQuality,
    MappingQuality,
    ReadPosition,
}

#[derive(Clone, Copy)]
enum Group {
    Reference,
    Alternate,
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
        let alleles = evidence.likelihoods.alleles;
        let reference = alleles.iter().position(|a| a.isReference());
        let mut reads = Vec::new();
        if !vc.getGenotypes().isEmpty() {
            for (&sample, likelihoods) in evidence.reads.iter().zip(evidence.likelihoods.matrices) {
                if alleles.len() != likelihoods.values.len()
                    || sample.len() != likelihoods.evidenceCount
                {
                    return Err(internal(
                        "allele likelihood matrix dimensions do not match evidence",
                    ));
                }
                let rows = likelihoods
                    .values
                    .iter()
                    .map(|row| {
                        row.get(..sample.len())
                            .ok_or_else(|| internal("missing allele likelihood column"))
                    })
                    .collect::<HtsResult<Vec<_>>>()?;
                let matrix = LikelihoodMatrix::new(&rows, sample.len() as i32).map_err(internal)?;
                for (ba, read) in
                    bestAllelesBreakingTies(matrix, reference, evidence.isNaturalLog).zip(sample)
                {
                    if !ba.isInformative() || matches!(read.getMappingQuality(), 0 | 255) {
                        continue;
                    }
                    let allele = &alleles[ba.allele.expect("an informative read has an allele")];
                    let group = if allele.isReference() {
                        Group::Reference
                    } else if vc.hasAllele(allele) {
                        Group::Alternate
                    } else {
                        // The read accessor can still fail before hasAllele
                        // discards the value. Do not remove this read early.
                        Group::Filtered
                    };
                    reads.push((read, group));
                }
            }
        }
        Ok(Self { reads })
    }

    fn fillQualsFromLikelihood(
        &self,
        vc: &VariantContext,
        test: RankSumTest,
    ) -> HtsResult<(Vec<f64>, Vec<f64>)> {
        let (mut reference, mut alternate) = (Vec::new(), Vec::new());
        for &(read, group) in &self.reads {
            let value = match test {
                RankSumTest::BaseQuality => {
                    base_quality_rank_sum_test::fromRead(read.alignment()?, vc)?
                }
                RankSumTest::MappingQuality => mapping_quality::getElementForRead(read, vc),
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
                match group {
                    Group::Reference => reference.push(x),
                    Group::Alternate => alternate.push(x),
                    Group::Filtered => {}
                }
            }
        }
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
            RankSumTest::MappingQuality => mapping_quality::getKeyNames()[0],
            RankSumTest::ReadPosition => READ_POS_RANK_SUM_KEY,
        };
        Ok((!z.is_nan()).then(|| (key, formatThreeDecimals(z))))
    }
}
