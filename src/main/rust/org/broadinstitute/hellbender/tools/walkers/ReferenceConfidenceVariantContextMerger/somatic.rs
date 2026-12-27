//! Mutect2 reference-confidence projection. Filtering INFO fields become
//! sample-specific FORMAT fields, including during a second merge.
use super::{error, generateAnnotationValueVector, getIndexesOfRelevantAllelesForGVCF,
    generateAD, Allele, Genotype, GenotypeBuilder, HtsResult, VariantAttribute as Value,
    VariantContext, VCFHeader};
use crate::{allele_subsetting_utils::generateAF, gatk_vcf_constants::*,
    variant_context_getters_native::{attributeToList, getAttributeAsDoubleArray}};
use ruhtsjdk::htsjdk::variant::{variantcontext::VariantContextBuilder, vcf::VCFConstants};

const SOMATIC_INFO_ANNOTATIONS_TO_MOVE: &[&str] = &[TUMOR_LOG_10_ODDS_KEY, SOMATIC_QUALITY_KEY];
const SOMATIC_FORMAT_ANNOTATIONS_TO_KEEP: &[&str] = &[
    ORIGINAL_CONTIG_MISMATCH_KEY, HAPLOTYPE_CALLER_PHASING_GT_KEY, HAPLOTYPE_CALLER_PHASING_ID_KEY,
    VCFConstants::PHASE_SET_KEY,
];
// Mutect2FilteringEngine.STANDARD_MUTECT_INFO_FIELDS_FOR_FILTERING, 4.7.0.0.
pub(crate) const STANDARD_MUTECT_INFO_FIELDS_FOR_FILTERING: &[&str] = &[
    MEDIAN_MAPPING_QUALITY_KEY, MEDIAN_BASE_QUALITY_KEY, MEDIAN_READ_POSITON_KEY, MEDIAN_FRAGMENT_LENGTH_KEY,
];

pub(super) fn aggregateFilters(vcs: &[VariantContext], builder: &mut VariantContextBuilder) {
    let mut filters = std::collections::BTreeSet::new();
    for vc in vcs {
        if vc.filtersWereApplied() {
            if !vc.isFiltered() {
                builder.passFilters();
                return;
            }
            filters.extend(vc.getFilters().iter().map(String::as_str));
        }
    }
    if filters.is_empty() { builder.passFilters(); }
    else { builder.filters(filters); }
}

pub(super) fn mergeRefConfidenceGenotypes(
    vc: &VariantContext, g: &Genotype, builder: &mut GenotypeBuilder,
    remapped: &[Allele], target: &[Allele], header: &VCFHeader, dropFiltering: bool,
) -> HtsResult<()> {
    builder.noAttributes();
    for &key in SOMATIC_FORMAT_ANNOTATIONS_TO_KEEP {
        if let Some(value) = g.getExtendedAttribute(key) {
            builder.attribute(key, value).map_err(error)?;
        }
    }
    let (indices, _) = getIndexesOfRelevantAllelesForGVCF(remapped, target, vc.getStart(), g, false)?;
    if let Some(depths) = g.getAD() {
        builder.AD(generateAD(depths, &indices).map_err(error)?);
    } else if g.hasDP() {
        let mut depths = vec![0; target.len()];
        depths[0] = g.getDP();
        builder.AD(depths);
    }
    if g.hasExtendedAttribute(ALLELE_FRACTION_KEY) {
        let af = getAttributeAsDoubleArray(g, ALLELE_FRACTION_KEY, 0.0)?.unwrap_or_else(|| vec![0.0]);
        builder.attribute(ALLELE_FRACTION_KEY, Value::Doubles(generateAF(&af, &indices).map_err(error)?))
            .map_err(error)?;
    } else if (g.isHomRef() || g.isNoCall()) && vc.getAlternateAlleles().len() == 1 {
        builder.attribute(ALLELE_FRACTION_KEY, Value::Doubles(vec![0.0; target.len() - 1]))
            .map_err(error)?;
    }
    for &key in SOMATIC_INFO_ANNOTATIONS_TO_MOVE {
        setPerSampleSomaticAttributes(vc, g, header, &indices, builder, key)?;
    }
    if !dropFiltering {
        for &key in STANDARD_MUTECT_INFO_FIELDS_FOR_FILTERING {
            setPerSampleSomaticAttributes(vc, g, header, &indices, builder, key)?;
        }
    }
    if vc.filtersWereApplied() && vc.getNSamples() == 1 && !g.isHomRef() && !vc.getFilters().is_empty() {
        builder.filters(vc.getFilters());
    }
    Ok(())
}

fn setPerSampleSomaticAttributes(
    vc: &VariantContext, g: &Genotype, header: &VCFHeader, indices: &[i32],
    builder: &mut GenotypeBuilder, key: &str,
) -> HtsResult<()> {
    let (count, raw) = if let Some(value) = g.getExtendedAttribute(key) {
        let field = header.getFormatHeaderLine(key).ok_or_else(|| error(
            "java.lang.NullPointerException: Cannot invoke \"htsjdk.variant.vcf.VCFFormatHeaderLine.getCountType()\" because the return value of \"htsjdk.variant.vcf.VCFHeader.getFormatHeaderLine(String)\" is null"
        ))?;
        (field.getCountType(), value)
    } else if let Some(value) = vc.getAttribute(key) {
        let field = header.getInfoHeaderLine(key).ok_or_else(|| error(
            "java.lang.NullPointerException: Cannot invoke \"htsjdk.variant.vcf.VCFInfoHeaderLine.getCountType()\" because the return value of \"htsjdk.variant.vcf.VCFHeader.getInfoHeaderLine(String)\" is null"
        ))?;
        (field.getCountType(), value.clone())
    } else {
        return Ok(());
    };
    let values = generateAnnotationValueVector(count, attributeToList(raw), indices)?;
    builder.attribute(key, Value::List(values)).map_err(error)?;
    Ok(())
}
