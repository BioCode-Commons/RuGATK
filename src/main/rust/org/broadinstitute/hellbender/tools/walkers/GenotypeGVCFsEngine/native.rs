//! GATK 4.7.0.0 GenotypeGVCFsEngine FORMAT operations on RuHTSJDK records.
#![allow(non_snake_case)]

use crate::reference_confidence_variant_context_merger_native::parseDepth;
use crate::{
    failure::{Failure, HtsResult},
    gatk_vcf_constants::{
        HAPLOTYPE_CALLER_PHASING_GT_KEY, MIN_DP_FORMAT_KEY, REFERENCE_GENOTYPE_QUALITY,
        STRAND_BIAS_BY_SAMPLE_KEY,
    },
};
use ruhtsjdk::htsjdk::variant::variantcontext::{
    Allele, Genotype, GenotypeBuilder, VariantAttribute, VariantContext,
};
use ruhtsjdk::htsjdk::variant::vcf::{VCFHeader, VCFMetadataLine};
use std::sync::Arc;

/// Only --include-non-variant-sites prioritizes records that start at this
/// locus. A force-output interval also uses locus traversal but keeps all
/// overlapping records. Both results are slices of the walker's active set.
pub fn getVariantSubsetToProcess(
    start: i32,
    preProcessedVariants: &[VariantContext],
    includeNonVariants: bool,
) -> HtsResult<&[VariantContext]> {
    if !includeNonVariants || preProcessedVariants.len() < 2 {
        return Ok(preProcessedVariants);
    }
    let mut matches = preProcessedVariants
        .iter()
        .filter(|vc| vc.getStart() == start);
    let Some(first) = matches.next() else {
        return Ok(preProcessedVariants);
    };
    if matches.next().is_some() {
        let loc = crate::simple_interval::SimpleInterval::new(
            Some(first.getContig()),
            first.getStart(),
            first.getEnd(),
        )
        .map_err(|e| Failure(3, e.to_string()))?;
        return Err(Failure(3, format!(
            "java.lang.IllegalStateException: Variant input contains more than one variant starting at location: {loc}"
        )));
    }
    Ok(std::slice::from_ref(first))
}

/// Build the header used by the output encoder. GenomicsDB returns samples
/// in callset order. GATK creates a TreeSet for the writer and looks up each
/// genotype by sample name independently of its input column.
pub fn setupVCFWriter(
    input: &VCFHeader,
    defaultToolVCFHeaderLines: impl IntoIterator<Item = VCFMetadataLine>,
    annotationDescriptions: impl IntoIterator<Item = VCFMetadataLine>,
    genotypingHeaders: impl IntoIterator<Item = VCFMetadataLine>,
    keepCombined: bool,
    dbsnp: bool,
) -> HtsResult<VCFHeader> {
    use crate::gatk_vcf_constants::{
        AS_QUAL_KEY, AS_RAW_QUAL_APPROX_KEY, LOW_QUAL_FILTER_NAME, MLE_ALLELE_COUNT_KEY,
        MLE_ALLELE_FREQUENCY_KEY,
    };
    use ruhtsjdk::htsjdk::variant::vcf::{
        VCFFilterHeaderLine, VCFFormatHeaderLine, VCFHeaderLineCount, VCFHeaderLineType as Type,
        VCFInfoHeaderLine, VCFStandardHeaderLines,
    };
    fn error(e: impl ToString) -> Failure {
        Failure(3, e.to_string())
    }
    let mut lines = input.getMetaDataInInputOrder();
    lines.extend(defaultToolVCFHeaderLines);
    lines.retain(|line| !line.getKey().starts_with("GVCFBlock"));
    lines.extend(annotationDescriptions);
    lines.extend(genotypingHeaders);
    lines.push(VCFInfoHeaderLine::new(
        MLE_ALLELE_COUNT_KEY, VCFHeaderLineCount::A, Type::Integer,
        "Maximum likelihood expectation (MLE) for the allele counts (not necessarily the same as the AC), for each ALT allele, in the same order as listed",
    ).map_err(error)?.into());
    lines.push(VCFInfoHeaderLine::new(
        MLE_ALLELE_FREQUENCY_KEY, VCFHeaderLineCount::A, Type::Float,
        "Maximum likelihood expectation (MLE) for the allele frequency (not necessarily the same as the AF), for each ALT allele, in the same order as listed",
    ).map_err(error)?.into());
    lines.push(VCFFormatHeaderLine::new(
        REFERENCE_GENOTYPE_QUALITY, 1, Type::Integer,
        "Unconditional reference genotype confidence, encoded as a phred quality -10*log10 p(genotype call is wrong)",
    ).map_err(error)?.into());
    lines.push(
        VCFStandardHeaderLines::getInfoLine("DP")
            .map_err(error)?
            .clone()
            .into(),
    );
    if keepCombined {
        lines.push(
            VCFInfoHeaderLine::new(
                AS_QUAL_KEY,
                1,
                Type::Float,
                "Allele-specific Variant Qual Score",
            )
            .map_err(error)?
            .into(),
        );
        lines.push(
            VCFInfoHeaderLine::new(
                AS_RAW_QUAL_APPROX_KEY,
                1,
                Type::String,
                "Allele-specific QUAL approximations",
            )
            .map_err(error)?
            .into(),
        );
    }
    if dbsnp {
        lines.push(
            VCFStandardHeaderLines::getInfoLine("DB")
                .map_err(error)?
                .clone()
                .into(),
        );
    }
    lines.push(
        VCFFilterHeaderLine::new(LOW_QUAL_FILTER_NAME, "Low quality")
            .map_err(error)?
            .into(),
    );
    // RuHTSJDK's cached ordering uses Java's UTF-16 code-unit comparisons.
    let samples = match input.getSampleNamesInOrder() {
        Some(names) => names.to_vec(),
        None => {
            let mut names = input.getGenotypeSamples().to_vec();
            names.sort_by(|a, b| a.encode_utf16().cmp(b.encode_utf16()));
            names
        }
    };
    VCFHeader::fromMetaDataAndSamples(lines, samples).map_err(error)
}

fn parseInt(attribute: &VariantAttribute) -> HtsResult<i32> {
    use VariantAttribute::*;
    match attribute {
        Integer(n) => Ok(*n),
        Long(n) => Ok(*n as i32),
        Float(n) => Ok(*n as i32),
        Double(n) => Ok(*n as i32),
        String(s) => parseDepth(s),
        Missing => parseDepth("."),
        _ => Err(Failure(
            3,
            "java.lang.IllegalArgumentException: Expected a Number or a String but found something else.".into(),
        )),
    }
}

pub fn excludeFromAnnotations(oldGT: &Genotype) -> bool {
    (oldGT.isHomRef() || oldGT.isNoCall()) && matches!(oldGT.getDP(), -1 | 0) && oldGT.getGQ() == 0
}

/// Preserve sample order. All mutable annotations remain independent.
/// Retain the input's immutable AD and PL arrays unless replaced or cleared.
pub fn cleanupGenotypeAnnotations(
    vc: &VariantContext,
    createRefGTs: bool,
    keepSB: bool,
) -> HtsResult<Vec<Genotype>> {
    cleanupGenotypeAnnotationsAs(vc, createRefGTs, keepSB)
}

/// Write directly into the destination collection. A VariantContext stores
/// Arc<Genotype>, while callers consuming a flat list need owned genotypes.
pub(super) fn cleanupGenotypeAnnotationsAs<T: From<Genotype>>(
    vc: &VariantContext,
    createRefGTs: bool,
    keepSB: bool,
) -> HtsResult<Vec<T>> {
    let genotypes = vc
        .getGenotypes()
        .iterator()
        .map_err(|e| Failure(3, e.to_string()))?;
    let mut result = Vec::with_capacity(genotypes.len());
    let mut ref_pair = None;
    let mut no_call_pair = None;
    for old in genotypes {
        // An absent DP remains absent in the output, but counts as zero
        // for the decision to synthesize AD or call a reference genotype.
        let (minimum, mut attrs) = old.withExtendedAttributes(|raw| -> HtsResult<_> {
            let minimum = raw.get(MIN_DP_FORMAT_KEY);
            let dp = minimum.map(parseInt).transpose()?;
            // MIN_DP and SB can account for the entire map of a reference
            // block. Avoid copying a map whose entries would all be removed.
            let retained = raw.len() - usize::from(minimum.is_some());
            let attrs = if retained == 0
                || (retained == 1 && !keepSB && raw.contains_key(STRAND_BIAS_BY_SAMPLE_KEY))
            {
                Default::default()
            } else {
                let mut attrs = raw.clone();
                attrs.remove(MIN_DP_FORMAT_KEY);
                if !keepSB {
                    attrs.remove(STRAND_BIAS_BY_SAMPLE_KEY);
                }
                attrs
            };
            Ok((dp, attrs))
        })?;
        let (mut dp, depth) = match minimum {
            Some(n) => (n, n),
            None => match old.getDP() {
                -1 => (-1, 0),
                n => (n, n),
            },
        };
        if let Some(pgt) = attrs.get_mut(HAPLOTYPE_CALLER_PHASING_GT_KEY) {
            if old.isHomVar() {
                *pgt = VariantAttribute::String("1|1".to_owned());
            }
        }
        let mut call_ref = false;
        if createRefGTs {
            let gq = old.getGQ();
            if depth > 0 && gq != -1 {
                attrs.insert(
                    REFERENCE_GENOTYPE_QUALITY.to_owned(),
                    VariantAttribute::Integer(gq),
                );
                call_ref = gq > 0;
            } else {
                dp = -1;
            }
        }
        let mut builder = GenotypeBuilder::fromGenotypeWithAttributes(old, attrs);
        builder.DP(dp);
        if old.getAD().is_none() && depth > 0 && vc.isVariant() {
            let mut values = vec![0; vc.getAlleles().len()];
            values[0] = depth;
            builder.AD(values);
        }
        if createRefGTs {
            let allele = || {
                if call_ref {
                    vc.getReference().clone()
                } else {
                    Allele::NO_CALL
                }
            };
            let ploidy = old.getAlleles().len();
            if ploidy == 2 {
                let pair: &mut Option<Arc<[Allele]>> = if call_ref {
                    &mut ref_pair
                } else {
                    &mut no_call_pair
                };
                builder.shared_alleles(
                    pair.get_or_insert_with(|| Arc::from([allele(), allele()]))
                        .clone(),
                );
            } else {
                builder.alleles(vec![allele(); ploidy]);
            }
            builder.noGQ().noPL();
        }
        result.push(T::from(builder.into_genotype()));
    }
    Ok(result)
}
