//! VariantAnnotatorEngine for a resolved list of joint-genotyping INFO
//! annotations. The caller supplies the command's shared random stream.
#![allow(non_snake_case)]

use crate::{
    annotation_utils_native::{formatFourDecimals, formatThreeDecimals},
    as_qual_by_depth_native as as_qd, as_strand_bias_test_native as as_sb,
    chromosome_counts_native as counts,
    excess_het_native::calculateEH,
    failure::HtsResult,
    gatk_vcf_constants::{
        AS_FISHER_STRAND_KEY, AS_INBREEDING_COEFFICIENT_KEY, AS_QUAL_BY_DEPTH_KEY, AS_QUAL_KEY,
        AS_RAW_RMS_MAPPING_QUALITY_KEY, AS_RMS_MAPPING_QUALITY_KEY, AS_SB_TABLE_KEY, AS_STRAND_ODDS_RATIO_KEY,
        EXCESS_HET_KEY, FISHER_STRAND_KEY, INBREEDING_COEFFICIENT_KEY, QUAL_BY_DEPTH_KEY,
        RAW_GENOTYPE_COUNT_KEY, RAW_QUAL_APPROX_KEY,
        STRAND_BIAS_BY_SAMPLE_KEY, STRAND_ODDS_RATIO_KEY, VARIANT_DEPTH_KEY,
    },
    genotype_gvcfs_regenotype_native::VariantAnnotatorEngine as Annotations,
    genotype_utils_native::{
        computeBothDiploidGenotypeCounts, computeDiploidGenotypeCounts, sampleCount,
    },
    inbreeding_coeff::calculateIC,
    math_utils_native::Log10Math,
    qual_by_depth_native as qd, rms_mapping_quality_native as mq,
    strand_bias_test_native::getTableFromSamples,
};
use ruhtsjdk::htsjdk::variant::{
    variantcontext::{VariantAttribute, VariantContext, VariantContextBuilder},
    vcf::VCFConstants,
};
use crate::utils::GaussianSource;

#[derive(Clone, Copy, Debug, PartialEq, Eq)]
pub enum InfoFieldAnnotation {
    ASInbreedingCoeff,
    ASRMSMappingQuality,
    ASBaseQualityRankSumTest,
    ASMappingQualityRankSumTest,
    ASReadPosRankSumTest,
    ASFisherStrand,
    ASStrandOddsRatio,
    BaseQualityRankSumTest,
    ChromosomeCounts,
    Coverage,
    ExcessHet,
    FisherStrand,
    InbreedingCoeff,
    #[cfg(feature = "gkl-bgzf")]
    IndelClassify,
    #[cfg(feature = "gkl-bgzf")]
    IndelLength,
    MappingQualityRankSumTest,
    ReadPosRankSumTest,
    StrandOddsRatio,
    RMSMappingQuality,
    ASQualByDepth,
    QualByDepth,
    RawGtCount,
}

impl InfoFieldAnnotation {
    pub(crate) fn asRankSum(self) -> Option<crate::as_rank_sum_test_native::Test> {
        use crate::as_rank_sum_test_native::Test;
        match self {
            Self::ASBaseQualityRankSumTest => Some(Test::BaseQuality),
            Self::ASMappingQualityRankSumTest => Some(Test::MappingQuality),
            Self::ASReadPosRankSumTest => Some(Test::ReadPos),
            _ => None,
        }
    }

}

use ruhtsjdk::htsjdk::variant::variantcontext::{Allele, VariantAttributes};
use std::{borrow::Cow, collections::HashMap};

/// Remapped alleles and the unboxed string for each original INFO value.
pub(crate) type RawAnnotationMap<'a> = HashMap<&'a str, Vec<(&'a [Allele], Cow<'a, str>)>>;

pub(crate) fn isRequestedReducibleRawKey(annotations: &[InfoFieldAnnotation], key: &str) -> bool {
    annotations
        .iter()
        .any(|a| a.getRawKeyNames().contains(&key))
}

pub(crate) fn combineAnnotations(
    infoAnnotations: &[InfoFieldAnnotation],
    allelesList: &[Allele],
    mut raw: RawAnnotationMap<'_>,
) -> HtsResult<VariantAttributes> {
    let mut combined = VariantAttributes::new();
    for &annotation in infoAnnotations {
        if raw.is_empty() {
            break;
        }
        let keys = annotation.getRawKeyNames();
        // Always try the primary key first. Once one is combined, all its
        // secondary keys disappear, even if they occurred earlier in the VCF.
        let Some(rows) = keys.iter().find_map(|&k| raw.remove(k)) else {
            continue;
        };
        let value = match annotation {
            InfoFieldAnnotation::ASRMSMappingQuality => crate::as_rms_mapping_quality_native::combineRawData(
                allelesList, rows.iter().map(|(a, text)| (*a, text.as_ref())),
            )?,
            a if a.asRankSum().is_some() => crate::as_rank_sum_test_native::combineRawData(
                allelesList, rows.iter().map(|(a, text)| (*a, text.as_ref())),
            )?,
            InfoFieldAnnotation::ASFisherStrand | InfoFieldAnnotation::ASStrandOddsRatio => {
                as_sb::combineRawData(allelesList, rows.iter().map(|(a, text)| (*a, text.as_ref())))?
            }
            InfoFieldAnnotation::RMSMappingQuality => {
                mq::combineRawData(rows.iter().map(|(_, text)| text.as_ref()))?
            }
            InfoFieldAnnotation::RawGtCount => crate::raw_gt_count_native::combineRawData(
                rows.iter().map(|(_, text)| text.as_ref()),
            )?,
            InfoFieldAnnotation::ASQualByDepth => as_qd::combineRawData(
                allelesList,
                rows.iter().map(|(alleles, text)| (*alleles, text.as_ref())),
            )?,
            _ => unreachable!("annotation without raw keys"),
        };
        combined.insert(keys[0].to_owned(), VariantAttribute::String(value));
        for &key in keys {
            raw.remove(key);
        }
    }
    Ok(combined)
}

/// The list must be in the order chosen by the annotation plugin descriptor.
/// Each annotation sees the same input, not earlier annotations' new values.
pub struct VariantAnnotatorEngine<'a, W: FnMut(&str)> {
    pub infoAnnotations: &'a [InfoFieldAnnotation],
    pub keepRawCombinedAnnotations: bool,
    pub rawAnnotationsToKeep: &'a [String],
    pub allowOlderRawKeyValues: bool,
    pub random: &'a mut dyn GaussianSource,
    pub math: Log10Math,
    pub warnedInbreedingCoeff: bool,
    pub warn: W,
}

// Readers continue to see the original attributes throughout a pass.
// Preserve edit order, including repeated writes and removals. Once all
// readers are done, transfer ownership of the original map and key order
// to the ordinary checked builder.
#[derive(Default)]
struct PendingAttributes(Vec<(String, Option<VariantAttribute>)>);

impl PendingAttributes {
    fn attribute(&mut self, key: impl Into<String>, value: VariantAttribute) {
        self.0.push((key.into(), Some(value)));
    }

    fn rmAttribute(&mut self, key: &str) {
        self.0.push((key.to_owned(), None));
    }

    fn finish(self, vc: VariantContext) -> HtsResult<VariantContext> {
        let mut builder = VariantContextBuilder::fromOwnedVariant(vc);
        for (key, value) in self.0 {
            if let Some(value) = value {
                builder.attribute(key, value);
            } else {
                builder.rmAttribute(&key);
            }
        }
        builder
            .makeOwned()
            .map_err(|e| crate::failure::Failure(3, e.to_string()))
    }
}

impl<W: FnMut(&str)> Annotations for VariantAnnotatorEngine<'_, W> {
    fn finalizeAnnotations(
        &mut self,
        vc: VariantContext,
        originalVC: &VariantContext,
    ) -> HtsResult<VariantContext> {
        let mut builder = PendingAttributes::default();
        for &annotation in self.infoAnnotations {
            match annotation {
                InfoFieldAnnotation::ASRMSMappingQuality => {
                    if let Some((value, projected)) = crate::as_rms_mapping_quality_native::finalizeRawData(
                        &vc, originalVC, &mut self.warn,
                    )? {
                        builder.attribute(AS_RMS_MAPPING_QUALITY_KEY, VariantAttribute::String(value));
                        if self.keepRawCombinedAnnotations {
                            builder.attribute(AS_RAW_RMS_MAPPING_QUALITY_KEY, VariantAttribute::String(projected));
                        }
                    }
                }
                InfoFieldAnnotation::ASBaseQualityRankSumTest
                | InfoFieldAnnotation::ASMappingQualityRankSumTest
                | InfoFieldAnnotation::ASReadPosRankSumTest => {
                    let test = annotation.asRankSum().unwrap();
                    if let Some((value, projected)) =
                        crate::as_rank_sum_test_native::finalizeRawData(test, &vc, originalVC, &mut self.warn)?
                    {
                        builder.attribute(test.getKeyNames()[0], VariantAttribute::String(value));
                        if self.keepRawCombinedAnnotations {
                            builder.attribute(test.getPrimaryRawKey(), VariantAttribute::String(projected));
                        }
                    }
                }
                InfoFieldAnnotation::ASFisherStrand | InfoFieldAnnotation::ASStrandOddsRatio => {
                    let test = if annotation == InfoFieldAnnotation::ASFisherStrand {
                        as_sb::Test::FisherStrand
                    } else {
                        as_sb::Test::StrandOddsRatio
                    };
                    if let Some((value, projected)) =
                        test.finalizeRawData(&vc, originalVC, &self.math, &mut self.warn)?
                    {
                        builder.attribute(test.getKeyNames()[0], VariantAttribute::String(value));
                        if self.keepRawCombinedAnnotations {
                            builder.attribute(AS_SB_TABLE_KEY, VariantAttribute::String(projected));
                        }
                    }
                }
                InfoFieldAnnotation::RMSMappingQuality => {
                    if let Some(mq) =
                        mq::finalizeRawData(&vc, self.allowOlderRawKeyValues, &mut self.warn)?
                    {
                        builder.attribute(
                            VCFConstants::RMS_MAPPING_QUALITY_KEY,
                            VariantAttribute::String(mq),
                        );
                    }
                }
                InfoFieldAnnotation::ASQualByDepth => {
                    if let Some(values) =
                        as_qd::finalizeRawData(&vc, originalVC.getAttributes(), self.random)?
                    {
                        for (key, value) in values {
                            builder.attribute(key, value);
                        }
                    }
                }
                // RawGtCount.finalizeRawData returns null. Its key is
                // still subject to the same raw attribute cleanup.
                _ => (),
            }
            if !self.keepRawCombinedAnnotations {
                for &key in annotation.getRawKeyNames() {
                    if vc.hasAttribute(key) {
                        builder.rmAttribute(key);
                    }
                }
            }
        }
        if !self.keepRawCombinedAnnotations {
            for key in [
                AS_QUAL_KEY,
                RAW_QUAL_APPROX_KEY,
                VARIANT_DEPTH_KEY,
                RAW_GENOTYPE_COUNT_KEY,
            ] {
                if vc.hasAttribute(key) {
                    builder.rmAttribute(key);
                }
            }
        }
        // Restore the original values even if finalizeRawData overwrote them.
        for key in self.rawAnnotationsToKeep {
            if let Some(value) = vc.getAttribute(key) {
                builder.attribute(key, value.clone());
            }
        }
        builder.finish(vc)
    }

    fn annotateContext(&mut self, vc: VariantContext, homRef: bool) -> HtsResult<VariantContext> {
        self.annotateContextWithFounders(vc, homRef, &[])
    }
}

impl<W: FnMut(&str)> VariantAnnotatorEngine<'_, W> {
    pub(crate) fn annotateContextWithFounders(
        &mut self, vc: VariantContext, homRef: bool, founderIds: &[String],
    ) -> HtsResult<VariantContext> {
        self.annotateWithEvidence::<false>(vc, homRef, founderIds, |_| Ok(None))
    }

    /// VariantAnnotator without a backing reads file builds a non-null
    /// likelihood matrix with zero columns for each sample. GenotypeGVCFs
    /// instead passes null. Specialize the choice outside the site loop.
    #[cfg(feature = "gkl-bgzf")]
    pub(crate) fn annotateWithEmptyLikelihoods(
        &mut self, vc: VariantContext, founderIds: &[String],
        asMQ: &mut crate::as_rms_mapping_quality_native::EmptyLikelihoods,
    ) -> HtsResult<VariantContext> {
        self.annotateWithEvidence::<true>(vc, false, founderIds, |site| asMQ.annotate(site).map(Some))
    }

    fn annotateWithEvidence<const EMPTY_LIKELIHOODS: bool>(
        &mut self, vc: VariantContext, homRef: bool, founderIds: &[String],
        mut asMQ: impl FnMut(&VariantContext) -> HtsResult<Option<String>>,
    ) -> HtsResult<VariantContext> {
        // GenotypeGVCFs supplies no read likelihoods. RMSMappingQuality
        // returns an empty map in this case, and RawGtCount returns null.
        // On hom-ref records the predicate selects only rank sums and MQ.
        if homRef {
            return Ok(vc);
        }
        let mut builder = PendingAttributes::default();
        let mut fractional = None;
        let mut strand_tables = None;
        let mut hasSampleSB = None;
        let genotypes = vc.getGenotypes();
        // Only ExcessHet and InbreedingCoeff call getFounderGenotypes.
        // Reuse one selected context for both. All allele frequencies, strand
        // tables and allele-specific statistics still use the entire record.
        let selected = if founderIds.is_empty() {
            None
        } else {
            Some(vc.getGenotypesForSamples(founderIds)
                .map_err(|e| crate::failure::Failure(3, e.to_string()))?)
        };
        let founders = selected.as_ref().unwrap_or(genotypes);
        for (i, &annotation) in self.infoAnnotations.iter().enumerate() {
            let result = match annotation {
                InfoFieldAnnotation::ASInbreedingCoeff => {
                    crate::as_inbreeding_coeff_native::annotate(&vc, &self.math)?
                        .map(|s| (AS_INBREEDING_COEFFICIENT_KEY, VariantAttribute::String(s)))
                }
                InfoFieldAnnotation::ASRMSMappingQuality => asMQ(&vc)?
                    .map(|value| (AS_RMS_MAPPING_QUALITY_KEY, VariantAttribute::String(value))),
                #[cfg(feature = "gkl-bgzf")]
                InfoFieldAnnotation::IndelClassify | InfoFieldAnnotation::IndelLength => {
                    use crate::gatk_vcf_constants::{FLOW_INDEL_CLASSIFY, FLOW_INDEL_LENGTH};
                    use crate::variant_annotator::flow_annotator_base::indelClassify;
                    let length = matches!(annotation, InfoFieldAnnotation::IndelLength);
                    let key = if length { FLOW_INDEL_LENGTH } else { FLOW_INDEL_CLASSIFY };
                    Some((key, indelClassify(&vc, length)))
                }
                // With no reads, coverage and rank sums leave existing INFO
                // intact. Genotype annotations have already run.
                InfoFieldAnnotation::BaseQualityRankSumTest
                | InfoFieldAnnotation::ASBaseQualityRankSumTest
                | InfoFieldAnnotation::ASMappingQualityRankSumTest
                | InfoFieldAnnotation::ASReadPosRankSumTest
                | InfoFieldAnnotation::MappingQualityRankSumTest
                | InfoFieldAnnotation::ReadPosRankSumTest
                | InfoFieldAnnotation::Coverage => None,
                InfoFieldAnnotation::ASFisherStrand | InfoFieldAnnotation::ASStrandOddsRatio => {
                    if !EMPTY_LIKELIHOODS || !vc.isVariant() {
                        continue;
                    }
                    // AS_StrandBiasTest returns an empty map on the genotype
                    // branch, even when ordinary FS and SOR consume FORMAT/SB.
                    let present = match hasSampleSB {
                        Some(found) => found,
                        None => {
                            let found = genotypes.iterator()
                                .map_err(|e| crate::failure::Failure(3, e.to_string()))?
                                .any(|gt| gt.hasExtendedAttribute(STRAND_BIAS_BY_SAMPLE_KEY));
                            hasSampleSB = Some(found);
                            found
                        }
                    };
                    if present {
                        continue;
                    }
                    // The fallback uses one aggregate table over all ALTs.
                    let (key, value) = if annotation == InfoFieldAnnotation::ASFisherStrand {
                        (AS_FISHER_STRAND_KEY, crate::fisher_strand::native::phredForTable([0; 4], &self.math)?)
                    } else {
                        (AS_STRAND_ODDS_RATIO_KEY, crate::strand_odds_ratio::native::calculateSOR([0; 4], f64::ln))
                    };
                    Some((key, VariantAttribute::String(formatThreeDecimals(value))))
                }
                InfoFieldAnnotation::FisherStrand | InfoFieldAnnotation::StrandOddsRatio => {
                    if !vc.isVariant() {
                        continue;
                    }
                    let tables = match strand_tables {
                        Some(cached) => cached,
                        None => {
                            let tables = getTableFromSamples(genotypes)?;
                            strand_tables = Some(tables);
                            tables
                        }
                    };
                    let tables = match tables {
                        Some(tables) => tables,
                        // Without FORMAT/SB, StrandBiasTest falls back to
                        // the likelihoods only if they are present.
                        None if EMPTY_LIKELIHOODS => Default::default(),
                        None => continue,
                    };
                    let (key, value) = if annotation == InfoFieldAnnotation::FisherStrand {
                        (
                            FISHER_STRAND_KEY,
                            crate::fisher_strand::native::phredForTable(tables.fisher, &self.math)?,
                        )
                    } else {
                        (
                            STRAND_ODDS_RATIO_KEY,
                            crate::strand_odds_ratio::native::calculateSOR(tables.odds, f64::ln),
                        )
                    };
                    Some((key, VariantAttribute::String(formatThreeDecimals(value))))
                }
                InfoFieldAnnotation::ExcessHet => {
                    let genotypes = founders;
                    if genotypes.size() == 0 || !vc.isVariant() {
                        continue;
                    }
                    // Both annotations use the same set of founders here.
                    // Avoid evaluating the fractional GQ path early when
                    // it could raise an exception before a later annotation.
                    let both = genotypes.size() >= 10
                        && self.infoAnnotations[i + 1..]
                            .contains(&InfoFieldAnnotation::InbreedingCoeff)
                        && genotypes
                            .iterator()
                            .is_ok_and(|mut g| g.all(|x| x.hasPL() || x.getGQ() >= -1));
                    let counts = if both {
                        let (rounded, raw) =
                            computeBothDiploidGenotypeCounts(&vc, genotypes, &self.math)?;
                        fractional = Some(raw);
                        rounded
                    } else {
                        computeDiploidGenotypeCounts(&vc, genotypes, true, &self.math)?
                    };
                    let (n, score) =
                        calculateEH(counts, sampleCount(genotypes, false)?, &self.math)?;
                    (n >= 1).then(|| {
                        (
                            EXCESS_HET_KEY,
                            VariantAttribute::String(formatFourDecimals(score)),
                        )
                    })
                }
                InfoFieldAnnotation::InbreedingCoeff => {
                    let genotypes = founders;
                    if genotypes.size() < 10 || !vc.isVariant() {
                        if !self.warnedInbreedingCoeff {
                            (self.warn)(&format!(
                                "InbreedingCoeff will not be calculated at position {}:{} and possibly subsequent; at least 10 samples must have called genotypes",
                                vc.getContig(), vc.getStart()
                            ));
                            self.warnedInbreedingCoeff = true;
                        }
                        continue;
                    }
                    let t = match fractional.take() {
                        Some(counts) => counts,
                        None => computeDiploidGenotypeCounts(&vc, genotypes, false, &self.math)?,
                    };
                    let n = sampleCount(genotypes, true)?;
                    let f = calculateIC(t.getRefs(), t.getHets(), t.getHoms(), n);
                    if n < 10 {
                        if !self.warnedInbreedingCoeff {
                            (self.warn)("InbreedingCoeff will not be calculated for at least one position; at least 10 samples must have called genotypes");
                            self.warnedInbreedingCoeff = true;
                        }
                        continue;
                    }
                    Some((
                        INBREEDING_COEFFICIENT_KEY,
                        VariantAttribute::String(formatFourDecimals(f)),
                    ))
                }
                InfoFieldAnnotation::ChromosomeCounts => {
                    let mut fields = counts::annotate(&vc)?;
                    for &key in counts::getKeyNames() {
                        if let Some(value) = fields.remove(key) {
                            builder.attribute(key, value);
                        }
                    }
                    continue;
                }
                InfoFieldAnnotation::RMSMappingQuality | InfoFieldAnnotation::RawGtCount => None,
                InfoFieldAnnotation::QualByDepth => {
                    let qd = if EMPTY_LIKELIHOODS {
                        qd::annotateWithEvidence(&vc, self.random, |_| Ok(Some(0)))?
                    } else {
                        qd::annotate(&vc, self.random)?
                    };
                    qd.map(|value| (QUAL_BY_DEPTH_KEY, VariantAttribute::String(value)))
                }
                InfoFieldAnnotation::ASQualByDepth => {
                    as_qd::finalizeRawData(&vc, vc.getAttributes(), self.random)?
                        .and_then(|mut map| map.remove(AS_QUAL_BY_DEPTH_KEY))
                        .map(|value| (AS_QUAL_BY_DEPTH_KEY, value))
                }
            };
            if let Some((key, value)) = result {
                builder.attribute(key, value);
            }
        }
        if builder.0.is_empty() {
            Ok(vc)
        } else {
            builder.finish(vc)
        }
    }
}

// INFO keys shared by the annotation headers and raw-field selection.
#[path = "ClippingRankSumTest.rs"]
pub mod clipping_rank_sum_test;
#[path = "LikelihoodRankSumTest.rs"]
pub mod likelihood_rank_sum_test;
#[path = "flow/HmerIndelNuc.rs"]
pub mod hmer_indel_nuc;
#[path = "VariantAnnotatorEngine/reads.rs"]
pub mod reads;
