//! AS_RMSMappingQuality as a reducible joint-genotyping annotation.
#![allow(non_snake_case)]

use crate::{
    annotation_utils_native::formatTwoDecimals,
    failure::{Failure, HtsResult},
    gatk_vcf_constants::AS_RAW_RMS_MAPPING_QUALITY_KEY,
};
use ruhtsjdk::htsjdk::variant::variantcontext::{Allele, VariantContext};
use rupicard_jdk::java::lang::{double, j_str::JStr};

fn error(e: impl ToString) -> Failure {
    Failure(3, e.to_string())
}

/// Read-backed accumulation uses the original likelihood allele identities,
/// not the trimmed output alleles. Only informative reads with available MQ
/// contribute; an observed zero MQ is distinct from a missing map entry.
#[derive(Default)]
pub(crate) struct ReadLikelihoods {
    alleleWarning: bool,
    genotypeWarning: bool,
}

impl ReadLikelihoods {
    fn warnOnce(issued: &mut bool, text: &str, warn: &mut impl FnMut(&str)) {
        if !*issued {
            *issued = true;
            warn(text);
        }
    }

    pub(crate) fn annotate<R: crate::variant_annotator_engine_native::reads::AnnotationRead>(
        &mut self,
        vc: &VariantContext,
        evidence: &crate::variant_annotator_engine_native::reads::ReadEvidence<'_, R>,
        useRaw: bool,
        warn: &mut impl FnMut(&str),
    ) -> HtsResult<String> {
        use crate::{allele_likelihoods_native::bestAllelesBreakingTies, likelihood_matrix::LikelihoodMatrix};
        let alleles = evidence.likelihoods.alleles;
        let reference = alleles.iter().position(Allele::isReference);
        let mut squares = vec![None; alleles.len()];
        for (&reads, sample) in evidence.reads.iter().zip(evidence.likelihoods.matrices) {
            if sample.values.len() != alleles.len() || sample.evidenceCount != reads.len() {
                return Err(error("allele likelihood matrix dimensions do not match evidence"));
            }
            let rows = sample.values.iter().map(|row| row.get(..reads.len())
                .ok_or_else(|| error("missing allele likelihood column"))).collect::<HtsResult<Vec<_>>>()?;
            let matrix = LikelihoodMatrix::new(&rows, reads.len() as i32).map_err(error)?;
            for (best, read) in bestAllelesBreakingTies(matrix, reference, evidence.isNaturalLog).zip(reads) {
                if !best.isInformative() { continue; }
                let mq = read.getMappingQuality();
                if mq == 255 { continue; }
                let slot = &mut squares[best.allele.expect("an informative read has an allele")];
                *slot = Some(slot.unwrap_or(0.0) + f64::from(mq.wrapping_mul(mq)));
            }
        }
        let lookup = |allele: &Allele| alleles.iter().position(|candidate| candidate == allele)
            .and_then(|index| squares[index]);
        if useRaw {
            return Ok(makeRawAnnotationString(vc.getAlleles().iter().map(lookup)));
        }
        // getADcounts executes before the missing-allele warnings. A null
        // genotype map is dereferenced only for an ALT present in the sums.
        let depths = if vc.getGenotypes().isEmpty() {
            Self::warnOnce(&mut self.genotypeWarning,
                "VC does not have genotypes -- annotations were calculated in wrong order", warn);
            None
        } else {
            Some(getADcounts(vc,warn)?)
        };
        let mut result = String::new();
        for (index, allele) in vc.getAlternateAlleles().iter().enumerate() {
            if !result.is_empty() { result.push(','); }
            if let Some(sum) = lookup(allele) {
                let depths = depths.as_ref().ok_or_else(|| error("java.lang.NullPointerException"))?;
                result.push_str(&formatTwoDecimals((sum/f64::from(depths[index+1])).sqrt()));
            } else {
                Self::warnOnce(&mut self.alleleWarning,
                    "ERROR: VC allele is not found in annotation alleles -- maybe there was trimming?", warn);
            }
        }
        Ok(result)
    }
}

/// Separate one-shot warnings for the two loggers in AS_RMSMappingQuality.
#[cfg(feature = "gkl-bgzf")]
#[derive(Default)]
pub(crate) struct EmptyLikelihoods {
    alleleWarning: bool,
    genotypeWarning: bool,
}

#[cfg(feature = "gkl-bgzf")]
impl EmptyLikelihoods {
    fn warn(issued: &mut bool, text: &str) {
        if !*issued {
            *issued = true;
            if crate::command_line_program_native::warnEnabled() {
                crate::gatk_annotation_plugin_native::warning("AS_RMSMappingQuality", format_args!("{text}"));
            }
        }
    }

    /// No informative evidence means the per-allele square-sum map has no
    /// ALT entries. getADcounts still precedes the missing-allele warning.
    /// Validate the same AD indices without accumulating unused depths.
    pub(crate) fn annotate(&mut self, vc: &VariantContext) -> HtsResult<String> {
        let genotypes = vc.getGenotypes();
        let alleles = vc.getAlleles().len();
        if genotypes.isEmpty() {
            Self::warn(&mut self.genotypeWarning, "VC does not have genotypes -- annotations were calculated in wrong order");
        } else if alleles > 1 {
            for gt in genotypes.iterator().map_err(error)? {
                if let Some(ad) = gt.getAD() {
                    if ad.len() < alleles {
                        return Err(error(format!(
                            "java.lang.ArrayIndexOutOfBoundsException: Index {} out of bounds for length {}",
                            ad.len().max(1), ad.len(),
                        )));
                    }
                }
            }
        }
        if alleles > 1 {
            Self::warn(&mut self.alleleWarning, "ERROR: VC allele is not found in annotation alleles -- maybe there was trimming?");
        }
        // The Java formatter appends neither a value nor a delimiter for
        // missing ALT entries. HTSJDK writes the key with an empty value.
        Ok(String::new())
    }
}

fn parseRawDataString(raw: &str, n: usize) -> HtsResult<Vec<Option<f64>>> {
    let mut values = vec![None; n];
    for (i, part) in raw.trim_end_matches('|').split('|').enumerate() {
        let slot = values.get_mut(i).ok_or_else(|| error(format!(
            "java.lang.IndexOutOfBoundsException: Index {i} out of bounds for length {n}"
        )))?;
        if !part.is_empty() {
            *slot = Some(double::parseDouble(&JStr::from(part)).map_err(error)?);
        }
    }
    Ok(values)
}

fn makeRawAnnotationString(values: impl IntoIterator<Item = Option<f64>>) -> String {
    let mut result = String::new();
    for value in values {
        if !result.is_empty() {
            result.push('|');
        }
        if let Some(value) = value {
            result.push_str(&formatTwoDecimals(value));
        } else {
            use crate::variant_annotator_engine_native::InfoFieldAnnotation::ASRMSMappingQuality;
            result.push_str(ASRMSMappingQuality.getEmptyRawValue());
        }
    }
    result
}

pub(crate) fn combineRawData<'a>(
    targets: &[Allele],
    rows: impl IntoIterator<Item = (&'a [Allele], &'a str)>,
) -> HtsResult<String> {
    let mut totals = vec![None; targets.len()];
    for (alleles, raw) in rows {
        let squares = parseRawDataString(raw, alleles.len())?;
        for (a, sum) in targets.iter().zip(&mut totals) {
            if let Some(value) = alleles.iter().rposition(|x| x == a).and_then(|i| squares[i]) {
                *sum = Some(sum.map_or(value, |s| s + value));
            }
        }
    }
    Ok(makeRawAnnotationString(totals))
}

fn getADcounts(vc: &VariantContext, warn: &mut impl FnMut(&str)) -> HtsResult<Vec<i32>> {
    let genotypes = vc.getGenotypes();
    if genotypes.size() == 0 {
        warn("VC does not have genotypes -- annotations were calculated in wrong order");
        return Err(error("java.lang.NullPointerException"));
    }
    let mut depths = vec![0i32; vc.getAlleles().len()];
    for gt in genotypes.iterator().map_err(error)? {
        if let Some(ad) = gt.getAD() {
            for (i, d) in depths.iter_mut().enumerate().skip(1) {
                let value = ad.get(i).ok_or_else(|| error(format!(
                    "java.lang.ArrayIndexOutOfBoundsException: Index {i} out of bounds for length {}", ad.len()
                )))?;
                *d = d.wrapping_add(*value);
            }
        }
    }
    Ok(depths)
}

pub(crate) fn finalizeRawData(
    vc: &VariantContext,
    originalVC: &VariantContext,
    warn: &mut impl FnMut(&str),
) -> HtsResult<Option<(String, String)>> {
    if !vc.hasAttribute(AS_RAW_RMS_MAPPING_QUALITY_KEY) {
        return Ok(None);
    }
    let Some(raw) = vc.getAttributeAsString(AS_RAW_RMS_MAPPING_QUALITY_KEY, "") else {
        return Ok(None);
    };
    let original = originalVC.getAlleles();
    let values = parseRawDataString(&raw, original.len())?;
    let depths = getADcounts(vc, warn)?;
    let lookup = |a: &Allele| original.iter().position(|x| x == a);
    let mut reduced = String::new();
    for (a, depth) in vc.getAlternateAlleles().iter().zip(&depths[1..]) {
        if !reduced.is_empty() {
            reduced.push(',');
        }
        match lookup(a).map(|i| values[i]) {
            Some(Some(value)) => reduced.push_str(&formatTwoDecimals((value / f64::from(*depth)).sqrt())),
            Some(None) => reduced.push('.'),
            None => warn("ERROR: VC allele is not found in annotation alleles -- maybe there was trimming?"),
        }
    }
    let projected = vc.getAlleles().iter().map(|a| lookup(a).and_then(|i| values[i]));
    Ok(Some((reduced, makeRawAnnotationString(projected))))
}
