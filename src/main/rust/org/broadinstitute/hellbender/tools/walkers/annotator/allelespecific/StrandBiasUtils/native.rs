//! StrandBiasUtils.java. Per-allele strand-count vectors in a somatic VCF.
#![allow(non_snake_case)]
use crate::{
    annotation_utils_native::{decodeAnyASList,decodeAnyASListWithRawDelim},
    failure::HtsResult, gatk_vcf_constants::AS_SB_TABLE_KEY, queryname_sam::exception,
};
use ruhtsjdk::htsjdk::variant::variantcontext::VariantContext;
use rupicard_jdk::java::lang::{integer,j_str::JStr};

pub(crate) fn getSBsForAlleles(vc:&VariantContext)->HtsResult<Vec<Vec<i32>>> {
    let Some(sb)=vc.getAttributeAsString(AS_SB_TABLE_KEY,None) else {return Ok(Vec::new())};
    decodeAnyASListWithRawDelim(&sb).into_iter().map(|pair|{
        decodeAnyASList(&pair).into_iter().map(|raw| {
            let field=raw.trim_matches(|c|c<=' ');
            integer::parseInt(&JStr::from(field)).map_err(|_|exception(
                "java.lang.NumberFormatException",format!("For input string: \"{field}\"")
            ))
        }).collect()
    }).collect()
}

pub(crate) fn encode(values:&[i32])->String {
    values.iter().map(i32::to_string).collect::<Vec<_>>().join(",")
}

use crate::{
    strand_bias_test_native::getContingencyTableWithAlleles,
    variant_annotator_engine_native::reads::{AnnotationRead, ReadEvidence},
};

const MIN_COUNT: i32 = 2;

/// Reuse the evidence scan done for a called genotype's FORMAT/SB. INFO
/// also visits samples with no called genotype, in likelihood sample order.
/// Counts and memoized sample tables live for one VC only.
pub(crate) struct StrandCounts {
    first: Option<[i32; 4]>,
    remaining: Vec<Option<[i32; 4]>>,
    counts: Vec<[i32; 2]>,
}

impl StrandCounts {
    pub(crate) fn new(alleles: usize, samples: usize) -> Self {
        // In a single sample the unthresholded table can be cleared or
        // retained directly. Multiple samples share one scratch table.
        Self {
            first: None,
            remaining: vec![None; samples.saturating_sub(1)],
            counts: vec![[0; 2]; if samples > 1 { alleles * 2 } else { alleles }],
        }
    }

    pub(crate) fn getStrandCountsFromLikelihoodMap<R: AnnotationRead>(
        &mut self,
        vc: &VariantContext,
        likelihoods: &ReadEvidence<'_, R>,
        i: usize,
    ) -> HtsResult<[i32; 4]> {
        let cached = if i == 0 { &mut self.first } else { &mut self.remaining[i - 1] };
        if let Some(table) = *cached {
            return Ok(table);
        }
        let (combined, scratch) = self.counts.split_at_mut(vc.getAlleles().len());
        let single = scratch.is_empty();
        let sample = if single { &mut *combined } else { &mut *scratch };
        sample.fill([0, 0]);
        let table = getContingencyTableWithAlleles(
            vc,
            likelihoods.likelihoods.alleles,
            likelihoods.likelihoods.matrices[i],
            likelihoods.isNaturalLog,
            |j| Ok(likelihoods.reads[i][j].isReverseStrand()),
            |allele, slot, strand| {
                // updateTable accepts a reference match ignoring reference
                // state. combineAttributeMap subsequently looks up the exact
                // VC allele. A state-only mismatch counts for the threshold
                // but is not added to the output reference entry.
                if slot != 0 || allele.isReference() {
                    sample[slot][strand] = sample[slot][strand].wrapping_add(1);
                }
            },
        )?;
        let keep = table.into_iter().fold(0_i32, i32::wrapping_add) > MIN_COUNT;
        if single {
            if !keep {
                combined.fill([0, 0]);
            }
        } else if keep {
            for (target, row) in combined.iter_mut().zip(scratch.iter()) {
                target[0] = target[0].wrapping_add(row[0]);
                target[1] = target[1].wrapping_add(row[1]);
            }
        }
        *cached = Some(table);
        Ok(table)
    }
}

pub(crate) fn computeSBAnnotation<R: AnnotationRead>(
    vc: &VariantContext,
    likelihoods: &ReadEvidence<'_, R>,
    mut counts: StrandCounts,
) -> HtsResult<String> {
    let alleles = vc.getAlleles();
    let refs = alleles.iter().filter(|a| a.isReference()).count();
    if refs != 1 {
        let kind = if refs == 0 { "no" } else { "multiple" };
        return Err(exception(
            "java.lang.IllegalArgumentException",
            format!("ERROR: {kind} reference alleles found in annotation data\n"),
        ));
    }
    for i in 0..likelihoods.sampleNames.len() {
        counts.getStrandCountsFromLikelihoodMap(vc, likelihoods, i)?;
    }
    let combined = &counts.counts[..alleles.len()];
    Ok(crate::as_strand_bias_test_native::makeRawAnnotationString(
        combined.iter().map(|row| Some(row.as_slice())),
    ))
}
