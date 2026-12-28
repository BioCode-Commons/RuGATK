//! Joint genotyping uses the strand counts already present in the gVCF.
#![allow(non_snake_case)]

use crate::{
    annotation_utils_native::formatThreeDecimals,
    as_fisher_strand, as_strand_odds_ratio,
    failure::{Failure, HtsResult},
    gatk_vcf_constants::AS_SB_TABLE_KEY,
    math_utils_native::Log10Math,
};
use ruhtsjdk::htsjdk::variant::variantcontext::{Allele, VariantContext};
use rupicard_jdk::java::lang::{integer, j_str::JStr};
use std::borrow::Cow;

fn error(message: impl ToString) -> Failure {
    Failure(3, message.to_string())
}

fn parseRawDataString(raw: &str, count: usize) -> HtsResult<Vec<Vec<i32>>> {
    let text = if raw.starts_with('[') && raw.ends_with(']') {
        Cow::Owned(raw[1..raw.len()-1].chars()
            .filter(|c| !matches!(c, ' ' | '\t'..='\r')).collect::<String>())
    } else {
        Cow::Borrowed(raw)
    };
    if text.split('|').count() != count {
        return Err(error("java.lang.IllegalStateException: Number of alleles and number of allele-specific entries do not match.  Allele-specific annotations should have an entry for each allele including the reference."));
    }
    text.split('|').map(|entry| {
        entry.split(',').filter(|part| !part.is_empty()).map(|part| {
            let part = part.trim_matches(|c| c <= ' ');
            part.parse::<i32>().or_else(|_| integer::parseInt(&JStr::from(part)).map_err(error))
        }).collect()
    }).collect()
}

fn count(pair: &[i32], i: usize) -> HtsResult<i32> {
    pair.get(i).copied().ok_or_else(|| error(format!(
        "java.lang.IndexOutOfBoundsException: Index {i} out of bounds for length {}", pair.len()
    )))
}

pub(crate) fn makeRawAnnotationString<'a>(rows: impl IntoIterator<Item=Option<&'a [i32]>>) -> String {
    use std::fmt::Write;
    let mut result = String::new();
    for row in rows {
        if !result.is_empty() {
            result.push('|');
        }
        for (i, n) in row.unwrap_or(&[0, 0]).iter().enumerate() {
            if i > 0 {
                result.push(',');
            }
            write!(&mut result, "{n}").expect("String write");
        }
    }
    result
}

pub(crate) fn combineRawData<'a>(
    targets: &[Allele],
    rows: impl IntoIterator<Item=(&'a [Allele], &'a str)>,
) -> HtsResult<String> {
    let mut combined: Vec<Option<Vec<i32>>> = vec![None; targets.len()];
    for (alleles, raw) in rows {
        let counts = parseRawDataString(raw, alleles.len())?;
        for (target, slot) in targets.iter().zip(&mut combined) {
            // Repeated remapped alleles replace each other in the source
            // map before StrandBiasUtils.combineAttributeMap adds each row.
            let Some(i) = alleles.iter().rposition(|a| a == target) else { continue };
            let pair = &counts[i];
            if let Some(previous) = slot {
                for strand in 0..2 {
                    previous[strand] = count(previous, strand)?.wrapping_add(count(pair, strand)?);
                }
            } else if pair.is_empty() {
                *slot = Some(Vec::new());
            } else {
                *slot = Some(vec![count(pair, 0)?, count(pair, 1)?]);
            }
        }
    }
    Ok(makeRawAnnotationString(combined.iter().map(Option::as_deref)))
}

#[derive(Clone, Copy)]
pub(crate) enum Test {
    FisherStrand,
    StrandOddsRatio,
}

impl Test {
    pub(crate) fn getKeyNames(self) -> &'static [&'static str] {
        match self {
            Self::FisherStrand => as_fisher_strand::getKeyNames(),
            Self::StrandOddsRatio => as_strand_odds_ratio::getKeyNames(),
        }
    }

    pub(crate) fn finalizeRawData(
        self,
        vc: &VariantContext,
        originalVC: &VariantContext,
        math: &Log10Math,
        warn: &mut impl FnMut(&str),
    ) -> HtsResult<Option<(String, String)>> {
        if !vc.hasAttribute(AS_SB_TABLE_KEY) {
            return Ok(None);
        }
        let Some(raw) = vc.getAttributeAsString(AS_SB_TABLE_KEY, "") else {
            return Ok(None);
        };
        let original = originalVC.getAlleles();
        let counts = parseRawDataString(&raw, original.len())?;
        let mut reduced = Vec::with_capacity(counts.len());
        for (i, pair) in counts.iter().enumerate() {
            if pair.is_empty() || (i == 0 && matches!(self, Self::FisherStrand)) {
                reduced.push(None);
                continue;
            }
            let table = [
                count(&counts[0], 0)?, count(&counts[0], 1)?, count(pair, 0)?, count(pair, 1)?,
            ];
            reduced.push(Some(match self {
                Self::FisherStrand => as_fisher_strand::calculateReducedData(table, math)?,
                Self::StrandOddsRatio => as_strand_odds_ratio::calculateReducedData(table),
            }));
        }
        let lookup = |allele: &Allele| original.iter().position(|a| a == allele);
        let mut annotation = String::new();
        for allele in vc.getAlternateAlleles() {
            if !annotation.is_empty() {
                annotation.push(',');
            }
            match lookup(allele).map(|i| reduced[i]) {
                Some(Some(value)) => annotation.push_str(&formatThreeDecimals(value)),
                Some(None) => annotation.push('.'),
                None => warn("ERROR: VC allele not found in annotation alleles -- maybe there was trimming?"),
            }
        }
        let projected = vc.getAlleles().iter().map(|a| lookup(a).map(|i| counts[i].as_slice()));
        Ok(Some((annotation, makeRawAnnotationString(projected))))
    }
}

/// Like AS_StrandBiasTest.annotateRawData, this entry point is used only
/// when likelihoods are present. Both tests write the same primary key.
#[cfg(all(feature = "jvm-free", not(feature = "htsjdk-jni")))]
pub(crate) fn annotateRawDataWithLikelihoods<
    R: crate::variant_annotator_engine_native::reads::AnnotationRead,
>(
    vc: &VariantContext,
    likelihoods: &crate::variant_annotator_engine_native::reads::ReadEvidence<'_, R>,
    counts: crate::strand_bias_utils_native::StrandCounts,
) -> HtsResult<String> {
    crate::strand_bias_utils_native::computeSBAnnotation(vc, likelihoods, counts)
}
