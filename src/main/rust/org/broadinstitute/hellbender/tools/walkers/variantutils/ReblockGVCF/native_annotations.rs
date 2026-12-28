//! INFO fields emitted by ReblockGVCF after allele subsetting.
#![allow(non_snake_case)]

use super::native_genotypes::{
    element, error, getGenotypePosteriorsOtherwiseLikelihoods, hasGenotypeValuesArray,
};
use crate::{
    allele_subsetting_utils::native as subset,
    as_qual_by_depth_native,
    failure::HtsResult,
    gatk_vcf_constants::*,
    genotype_assignment_method::GenotypeAssignmentMethod::BEST_MATCH_TO_ORIGINAL,
    genotype_gvcfs_header_native::GenotypeAnnotations,
    qual_by_depth_native,
    variant_annotator_engine_native::InfoFieldAnnotation as Info,
};
use ruhtsjdk::htsjdk::variant::{
    variantcontext::{Allele, Genotype, VariantAttribute as Value, VariantAttributes, VariantContext},
    vcf::VCFConstants,
};
use rupicard_jdk::java::lang::{integer, j_str::JStr, math::round_f64};
use std::{borrow::Cow, fmt::Write};

pub(super) const REMOVE: &[&str] = &[
    "GVCFBlock",
    HAPLOTYPE_SCORE_KEY,
    INBREEDING_COEFFICIENT_KEY,
    MLE_ALLELE_COUNT_KEY,
    MLE_ALLELE_FREQUENCY_KEY,
    EXCESS_HET_KEY,
    AS_INBREEDING_COEFFICIENT_KEY,
    DOWNSAMPLED_KEY,
];

/// The original method returns the very same attributes when allele counts
/// match. None tells the caller to reuse the original map in that case.
pub(super) fn subsetAnnotationsIfNecessary(
    annotations: &[Info],
    genotypes: &GenotypeAnnotations,
    doQualApprox: bool,
    posteriorsKey: Option<&str>,
    original: &VariantContext,
    regenotyped: &VariantContext,
    annotationsToKeep: &[String],
) -> HtsResult<Option<VariantAttributes>> {
    if regenotyped.getNAlleles() == original.getNAlleles() {
        return Ok(None);
    }
    let invalid = || error("java.lang.IllegalArgumentException: target allele list is not a permutation of the original allele list");
    if regenotyped.getNAlleles() > original.getNAlleles() {
        return Err(invalid());
    }
    let relevantIndices = regenotyped.getAlleles().iter()
        .map(|a| usize::try_from(original.getAlleleIndex(a)).map_err(|_| invalid()))
        .collect::<HtsResult<Vec<_>>>()?;
    let mut out = VariantAttributes::new();
    composeUpdatedAnnotations(
        &mut out, doQualApprox, posteriorsKey, original, annotations, genotypes,
        &relevantIndices, regenotyped, annotationsToKeep,
    )?;
    Ok(Some(out))
}

#[allow(clippy::too_many_arguments)]
pub(super) fn composeUpdatedAnnotations(
    destination: &mut VariantAttributes,
    doQualApprox: bool,
    posteriorsKey: Option<&str>,
    variant: &VariantContext,
    annotations: &[Info],
    genotypes: &GenotypeAnnotations,
    relevantIndices: &[usize],
    updatedAllelesVC: &VariantContext,
    annotationsToKeep: &[String],
) -> HtsResult<()> {
    updateMQAnnotations(destination, variant)?;
    copyInfoAnnotations(destination, variant, annotations, genotypes, relevantIndices)?;
    let g = updatedAllelesVC.getGenotypeByIndex(0).map_err(error)?
        .ok_or_else(|| error("java.lang.NullPointerException"))?;
    if doQualApprox {
        if hasGenotypeValuesArray(posteriorsKey, g) {
            addQualAnnotations(destination, posteriorsKey, annotations, updatedAllelesVC, g)?;
        }
    } else {
        // Reblocked inputs preserve these two fields even if not selected
        // by the engine. In particular the original AS_VarDP wins here.
        copy(destination, variant, AS_VARIANT_DEPTH_KEY);
        copy(destination, variant, RAW_QUAL_APPROX_KEY);
    }
    let hasReference = g.getAlleles().iter().any(Allele::isReference);
    let counts = if hasReference { [0, 1, 0] } else { [0, 0, 1] };
    destination.insert(
        RAW_GENOTYPE_COUNT_KEY.into(),
        Value::List(counts.into_iter().map(Value::Integer).collect()),
    );
    // Explicitly kept fields have the last word, including keys that
    // already have a projected or recomputed value above.
    for key in annotationsToKeep {
        copy(destination, variant, key);
    }
    Ok(())
}

fn copy(destination: &mut VariantAttributes, source: &VariantContext, key: &str) {
    if let Some(value) = source.getAttribute(key) {
        destination.insert(key.to_owned(), value.clone());
    }
}

fn parseDepth(value: &Value) -> HtsResult<i32> {
    let text = match value {
        Value::Integer(dp) => return Ok(*dp),
        Value::String(s) => Cow::Borrowed(s.as_str()),
        Value::Null => return Err(error("java.lang.NullPointerException")),
        _ => Cow::Owned(value.to_string()),
    };
    text.parse::<i32>().or_else(|_| integer::parseInt(&JStr::from(text.as_ref())).map_err(error))
}

fn addQualAnnotations(
    destination: &mut VariantAttributes,
    posteriorsKey: Option<&str>,
    annotations: &[Info],
    updatedAllelesVC: &VariantContext,
    g: &Genotype,
) -> HtsResult<()> {
    // The Java guard accepts posteriors without PLs, but this first access
    // unconditionally uses PL. Only the projected ALT values prefer PP.
    let pl = g.getPL().ok_or_else(|| error("java.lang.NullPointerException"))?;
    destination.insert(RAW_QUAL_APPROX_KEY.into(), Value::Integer(element(pl, 0)?));
    let gs = updatedAllelesVC.getGenotypes();
    let mut varDP = qual_by_depth_native::getDepth(gs)?;
    if varDP == 0 {
        varDP = match destination.get(VCFConstants::DEPTH_KEY) {
            Some(dp) => parseDepth(dp)?,
            None => 1,
        };
    }
    destination.insert(VARIANT_DEPTH_KEY.into(), Value::Integer(varDP));
    if !annotations.contains(&Info::ASQualByDepth) {
        return Ok(());
    }
    let mut quals = String::from("|");
    for (i, alt) in updatedAllelesVC.getAlternateAlleles().iter().enumerate() {
        if i != 0 {
            quals.push('|');
        }
        if *alt == Allele::NON_REF_ALLELE || *alt == Allele::SPAN_DEL {
            quals.push('0');
            continue;
        }
        let keep = [updatedAllelesVC.getReference().clone(), alt.clone()];
        let projected = subset::subsetAlleles(
            gs, g.getPloidy(), updatedAllelesVC.getAlleles(), &keep, BEST_MATCH_TO_ORIGINAL,
        )?;
        let subsetted = projected.get(0).map_err(error)?;
        let value = match getGenotypePosteriorsOtherwiseLikelihoods(subsetted, posteriorsKey)? {
            Some(values) => element(&values, 0)?,
            None => 0,
        };
        write!(quals, "{value}").expect("writing to a String");
    }
    destination.insert(AS_RAW_QUAL_APPROX_KEY.into(), Value::String(quals));
    if let Some(depths) = as_qual_by_depth_native::getAlleleDepths(gs)? {
        let mut encoded = String::new();
        for (i, dp) in depths.iter().enumerate() {
            if i != 0 {
                encoded.push('|');
            }
            write!(encoded, "{dp}").expect("writing to a String");
        }
        destination.insert(AS_VARIANT_DEPTH_KEY.into(), Value::String(encoded));
    }
    Ok(())
}

fn updateMQAnnotations(
    destination: &mut VariantAttributes,
    source: &VariantContext,
) -> HtsResult<()> {
    if source.hasAttribute(RAW_MAPPING_QUALITY_WITH_DEPTH_KEY) {
        return Ok(());
    }
    // MQ conversion precedes DP parsing, including on malformed inputs.
    let legacy = source.hasAttribute(RAW_RMS_MAPPING_QUALITY_DEPRECATED);
    let mq = if legacy {
        source.getAttributeAsDouble(RAW_RMS_MAPPING_QUALITY_DEPRECATED, 0.0)
    } else {
        source.getAttributeAsDouble(VCFConstants::RMS_MAPPING_QUALITY_KEY, 60.0)
    }.map_err(error)?;
    let dp = source.getAttributeAsInt(VCFConstants::DEPTH_KEY, 0).map_err(error)?;
    let raw = if legacy { mq } else { mq * mq * f64::from(dp) };
    let rawMqValue = round_f64(raw) as i32;
    destination.insert(
        RAW_MAPPING_QUALITY_WITH_DEPTH_KEY.into(),
        Value::String(format!("{rawMqValue},{dp}")),
    );
    if legacy {
        destination.insert(RAW_RMS_MAPPING_QUALITY_DEPRECATED.into(), Value::Double(mq));
        destination.insert(MAPPING_QUALITY_DEPTH_DEPRECATED.into(), Value::Integer(dp));
    }
    Ok(())
}

fn getKeyNames(annotation: Info) -> &'static [&'static str] {
    use Info::*;
    match annotation {
        ASBaseQualityRankSumTest => &[AS_BASE_QUAL_RANK_SUM_KEY],
        ASFisherStrand => &[AS_FISHER_STRAND_KEY],
        ASInbreedingCoeff => &[AS_INBREEDING_COEFFICIENT_KEY],
        ASMappingQualityRankSumTest => &[AS_MAP_QUAL_RANK_SUM_KEY],
        ASQualByDepth => &[AS_QUAL_BY_DEPTH_KEY],
        ASRMSMappingQuality => &[AS_RMS_MAPPING_QUALITY_KEY],
        ASReadPosRankSumTest => &[AS_READ_POS_RANK_SUM_KEY],
        ASStrandOddsRatio => &[AS_STRAND_ODDS_RATIO_KEY],
        BaseQualityRankSumTest => &[BASE_QUAL_RANK_SUM_KEY],
        ChromosomeCounts => crate::chromosome_counts_native::getKeyNames(),
        Coverage => &[VCFConstants::DEPTH_KEY],
        ExcessHet => &[EXCESS_HET_KEY],
        FisherStrand => &[FISHER_STRAND_KEY],
        InbreedingCoeff => &[INBREEDING_COEFFICIENT_KEY],
        #[cfg(all(feature = "gkl-bgzf", not(feature = "htsjdk-jni")))]
        IndelClassify => &[FLOW_INDEL_CLASSIFY],
        #[cfg(all(feature = "gkl-bgzf", not(feature = "htsjdk-jni")))]
        IndelLength => &[FLOW_INDEL_LENGTH],
        MappingQualityRankSumTest => &[MAP_QUAL_RANK_SUM_KEY],
        QualByDepth => &[QUAL_BY_DEPTH_KEY],
        // Unlike the AS annotations, RMSMappingQuality.getKeyNames
        // explicitly includes the raw key.
        RMSMappingQuality => &[VCFConstants::RMS_MAPPING_QUALITY_KEY, RAW_MAPPING_QUALITY_WITH_DEPTH_KEY],
        RawGtCount => &[RAW_GENOTYPE_COUNT_KEY],
        ReadPosRankSumTest => &[READ_POS_RANK_SUM_KEY],
        StrandOddsRatio => &[STRAND_ODDS_RATIO_KEY],
    }
}

/// Project only if a field is present and the allele count decreased.
/// Keep one shared R-index vector for the Java list remapping helpers.
struct Projection<'a> {
    source: &'a VariantContext,
    relevant: &'a [usize],
    indices: Option<Vec<i32>>,
}

impl Projection<'_> {
    fn copyAlleleSpecific(
        &mut self,
        out: &mut VariantAttributes,
        key: &str,
        reducible: bool,
        empty: &str,
    ) -> HtsResult<()> {
        let Some(value) = self.source.getAttribute(key) else { return Ok(()) };
        if self.relevant.len() >= self.source.getAlleles().len() {
            out.insert(key.into(), value.clone());
            return Ok(());
        }
        let delimiter = if reducible { "|" } else { "," };
        // AnnotationUtils keeps trailing empty tokens. Only a null source
        // gives the empty list and bypasses the NON_REF override.
        let text = match value {
            Value::Null => {
                out.insert(key.into(), Value::String(delimiter.repeat(self.relevant.len().saturating_sub(1))));
                return Ok(());
            }
            Value::String(s) => Cow::Borrowed(s.as_str()),
            _ => Cow::Owned(value.to_string()),
        };
        let cleaned;
        let text = if let Some(rest) = text.strip_prefix('[') {
            // A Java List.toString representation has outer brackets and
            // whitespace after each comma. The original strips the final
            // character whenever there is a leading '['.
            let (end, _) = rest.char_indices().next_back().ok_or_else(|| {
                error("java.lang.StringIndexOutOfBoundsException: begin 1, end 0, length 1")
            })?;
            cleaned = rest[..end].chars()
                .filter(|c| !matches!(c, ' ' | '\t' | '\r' | '\n' | '\x0b' | '\x0c'))
                .collect::<String>();
            cleaned.as_str()
        } else {
            text.as_ref()
        };
        let values = text.split(delimiter).collect();
        let indices = self.indices.get_or_insert_with(|| {
            self.relevant.iter().map(|&i| i as i32).collect()
        });
        let mut projected = if reducible {
            subset::remapRLengthList(values, indices, "")?
        } else {
            subset::remapALengthList(values, indices, "")?
        };
        let &last = self.relevant.last().ok_or_else(|| {
            error("java.lang.ArrayIndexOutOfBoundsException: Index -1 out of bounds for length 0")
        })?;
        let alleles = self.source.getAlleles();
        let lastAllele = alleles.get(last).ok_or_else(|| error(format!(
            "java.lang.IndexOutOfBoundsException: Index {last} out of bounds for length {}", alleles.len()
        )))?;
        if *lastAllele == Allele::NON_REF_ALLELE {
            *projected.last_mut().ok_or_else(|| {
                error("java.lang.IndexOutOfBoundsException: Index -1 out of bounds for length 0")
            })? = empty;
        }
        let mut result = projected.join(delimiter);
        if reducible {
            // AnnotationUtils.encodeAnyASListWithRawDelim removes all
            // brackets, including any within the individual fields.
            result.retain(|c| !matches!(c, '[' | ']'));
        }
        out.insert(key.into(), Value::String(result));
        Ok(())
    }
}

fn copyInfoAnnotations(
    out: &mut VariantAttributes,
    source: &VariantContext,
    annotations: &[Info],
    genotypes: &GenotypeAnnotations,
    relevant: &[usize],
) -> HtsResult<()> {
    let mut projection = Projection { source, relevant, indices: None };
    let mut copyMutect = genotypes.asStrandBias;
    let mut copiedStrandTable = false;
    for &annotation in annotations {
        // AS_StrandBiasMutectAnnotation is non-reducible. In plugin order
        // its A-length interpretation falls between AS_FS and AS_SOR.
        if copyMutect && annotation == Info::ASStrandOddsRatio {
            projection.copyAlleleSpecific(out, AS_SB_TABLE_KEY, false, "0")?;
            copiedStrandTable = false;
            copyMutect = false;
        }
        for &key in getKeyNames(annotation) {
            if !REMOVE.contains(&key) {
                copy(out, source, key);
            }
        }
        if !annotation.isAlleleSpecific() {
            continue;
        }
        // AS_InbreedingCoeff is the only non-reducible annotation in this
        // enum. Its single key is always on the removal list.
        for &key in annotation.getRawKeyNames() {
            if key == AS_SB_TABLE_KEY {
                if copiedStrandTable {
                    continue;
                }
                copiedStrandTable = true;
            }
            projection.copyAlleleSpecific(out, key, true, annotation.getEmptyRawValue())?;
        }
    }
    if copyMutect {
        projection.copyAlleleSpecific(out, AS_SB_TABLE_KEY, false, "0")?;
    }
    #[cfg(all(feature = "gkl-bgzf", not(feature = "htsjdk-jni")))]
    {
        for key in genotypes.flow.getKeyNames() {
            copy(out, source, key);
        }
        // The extra plugin selection also contains FORMAT keys, which
        // Java excludes from its concatenated INFO and JumboInfo list.
        let mut descriptions = Vec::new();
        genotypes.extra.getDescriptions(&mut descriptions)?;
        for line in descriptions {
            if line.getKey() == "INFO" {
                if let Some(key) = line.getID() {
                    if key == AS_UNIQUE_ALT_READ_SET_COUNT_KEY {
                        projection.copyAlleleSpecific(out, key, false, "0")?;
                    } else {
                        copy(out, source, key);
                    }
                }
            }
        }
    }
    for (selected, key) in [
        (genotypes.baseQuality, MEDIAN_BASE_QUALITY_KEY),
        (genotypes.fragmentLength, MEDIAN_FRAGMENT_LENGTH_KEY),
        (genotypes.mappingQuality, MEDIAN_MAPPING_QUALITY_KEY),
        (genotypes.readPosition, MEDIAN_READ_POSITON_KEY),
        (genotypes.tandemRepeat, STR_PRESENT_KEY),
        (genotypes.tandemRepeat, REPEAT_UNIT_KEY),
        (genotypes.tandemRepeat, REPEATS_PER_ALLELE_KEY),
    ] {
        if selected {
            copy(out, source, key);
        }
    }
    if genotypes.assemblyComplexity {
        // HEC is unbounded. The other two keys have count type A.
        copy(out, source, HAPLOTYPE_EQUIVALENCE_COUNTS_KEY);
        projection.copyAlleleSpecific(out, HAPLOTYPE_COMPLEXITY_KEY, false, "0")?;
        projection.copyAlleleSpecific(out, HAPLOTYPE_DOMINANCE_KEY, false, "0")?;
    }
    if genotypes.haplotypeFiltering {
        copy(out, source, HAPLOTYPES_BEFORE_FILTERING_KEY);
        copy(out, source, HAPLOTYPES_FILTERED_KEY);
    }
    Ok(())
}
