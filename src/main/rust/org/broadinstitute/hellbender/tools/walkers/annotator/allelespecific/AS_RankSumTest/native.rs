//! Allele-specific raw rank sums and combined gVCF histograms.
#![allow(non_snake_case)]
use crate::{
    annotation_utils_native::formatThreeDecimals,
    as_base_quality_rank_sum_test as base,
    as_mapping_quality_rank_sum_test as mapping,
    as_read_pos_rank_sum_test as position,
    failure::{Failure, HtsResult},
    histogram::Histogram,
};
use ruhtsjdk::htsjdk::variant::variantcontext::{Allele, VariantContext};
use rupicard_jdk::java::lang::{double, integer, j_str::JStr};

#[derive(Clone, Copy)]
pub(crate) enum Test {
    BaseQuality,
    MappingQuality,
    ReadPos,
}

impl Test {
    pub(crate) fn getKeyNames(self) -> &'static [&'static str] {
        match self {
            Self::BaseQuality => base::getKeyNames(),
            Self::MappingQuality => mapping::getKeyNames(),
            Self::ReadPos => position::getKeyNames(),
        }
    }

    pub(crate) fn getPrimaryRawKey(self) -> &'static str {
        match self {
            Self::BaseQuality => base::getPrimaryRawKey(),
            Self::MappingQuality => mapping::getPrimaryRawKey(),
            Self::ReadPos => position::getPrimaryRawKey(),
        }
    }

    pub(crate) fn descriptions(self) -> (&'static str, &'static str) {
        match self {
            Self::BaseQuality => (base::DESCRIPTION, base::RAW_DESCRIPTION),
            Self::MappingQuality => (mapping::DESCRIPTION, mapping::RAW_DESCRIPTION),
            Self::ReadPos => (position::DESCRIPTION, position::RAW_DESCRIPTION),
        }
    }
}

fn error(reason: impl ToString) -> Failure {
    Failure(3, reason.to_string())
}

#[cfg(all(feature = "jvm-free", not(feature = "htsjdk-jni")))]
pub(crate) fn annotateRawDataWithLikelihoods<'a, R: crate::variant_annotator_engine_native::reads::AnnotationRead>(
    vc: &VariantContext,
    evidence: &crate::variant_annotator_engine_native::reads::ReadEvidence<'a, R>,
    ranked: &mut Option<crate::rank_sum_test_native::RankedReads<'a, R>>,
    test: Test,
) -> HtsResult<String> {
    use crate::rank_sum_test_native::{RankSumTest, RankedReads};
    if vc.getNSamples() != 1 {
        return Err(error("java.lang.IllegalStateException: Calculating raw data for allele-specific rank sums requires variant context input with exactly one sample, as in a gVCF."));
    }
    let test = match test {
        Test::BaseQuality => RankSumTest::BaseQuality,
        Test::MappingQuality => RankSumTest::MappingQuality,
        Test::ReadPos => RankSumTest::ReadPosition,
    };
    let mut values = vec![Vec::new(); vc.getAlleles().len()];
    RankedReads::forSite(ranked, vc, evidence)?.forEachAlleleValue(vc, test, |row, value| {
        // AS_RankSumTest casts to int before compressing the observations.
        values[row].push(f64::from(value as i32));
    })?;
    let (reference, alternates) = values.split_first_mut()
        .ok_or_else(|| error("Missing reference in allele-specific rank sum"))?;
    let mut result = String::new();
    for alt in alternates {
        result.push('|');
        // No REF reads gives an empty field. No ALT reads gives NaN.
        if reference.is_empty() {
            continue;
        }
        // testFirstDominates sorts both inputs. The sorted reference
        // retains its multiset and is reusable with each alternate.
        let z = crate::mann_whitney_u::native::testFirstDominates(alt, reference).z;
        outputSingletonValueAsHistogram(z, &mut result)?;
    }
    Ok(result)
}

#[cfg(all(feature = "jvm-free", not(feature = "htsjdk-jni")))]
fn outputSingletonValueAsHistogram(z: f64, result: &mut String) -> HtsResult<()> {
    // The single-value Histogram.add overload skips NaN. An empty
    // histogram is then printed as NaN, unlike a missing histogram.
    if z.is_nan() {
        result.push_str("NaN");
    } else {
        let mut h = Histogram::default();
        h.addValue(z, 1)?;
        h.encode(result);
    }
    Ok(())
}

fn parseRawDataString(
    row: &[Allele],
    raw: &str,
    targets: &[Allele],
    histograms: &mut [Histogram],
) -> HtsResult<()> {
    if raw.is_empty() {
        return Err(error("java.lang.StringIndexOutOfBoundsException: Index 0 out of bounds for length 0"));
    }
    let raw = raw.strip_prefix('[').and_then(|s| s.strip_suffix(']')).unwrap_or(raw);
    // Java String.split removes trailing empty strings. Keep the reference
    // placeholder and interior empty fields aligned to the source alleles.
    for (i, values) in raw.trim_end_matches('|').split('|').enumerate() {
        let allele = row.get(i).ok_or_else(|| error(format!(
            "java.lang.IndexOutOfBoundsException: Index {i} out of bounds for length {}", row.len()
        )))?;
        if values.is_empty() {
            continue;
        }
        let mut discarded = Histogram::default();
        // Adding counts directly to a target bin is the same wrapping
        // integer sum as merging per-row histograms. Parse dropped alleles
        // too so they cannot bypass data validation.
        let h = match targets.iter().position(|target| target == allele) {
            Some(j) => &mut histograms[j],
            None => &mut discarded,
        };
        let mut fields = values.trim_end_matches(',').split(',');
        let mut index = 1;
        while let Some(raw_value) = fields.next() {
            let count = fields.next();
            if !raw_value.is_empty() {
                let text = raw_value.trim_matches(|c| c <= ' ');
                let value = double::parseDouble(&JStr::from(text)).map_err(error)?;
                if !value.is_nan() {
                    let count = count.ok_or_else(|| error(format!(
                        "java.lang.ArrayIndexOutOfBoundsException: Index {index} out of bounds for length {index}"
                    )))?;
                    if !count.is_empty() {
                        let count = count.trim_matches(|c| c <= ' ');
                        let n = integer::parseInt(&JStr::from(count)).map_err(error)?;
                        h.addValue(value, n)?;
                    }
                }
            }
            index += 2;
        }
    }
    Ok(())
}

fn makeCombinedAnnotationString(
    alleles: &[Allele],
    mut lookup: impl FnMut(&Allele) -> Option<usize>,
    histograms: &[Histogram],
) -> HtsResult<String> {
    let mut output = String::new();
    for (i, a) in alleles.iter().enumerate() {
        if !a.isReference() {
            if i > 0 {
                output.push('|');
            }
            let n = lookup(a).ok_or_else(|| error("java.lang.NullPointerException"))?;
            if !histograms[n].isEmpty() {
                histograms[n].encode(&mut output);
            }
        }
    }
    Ok(output)
}

pub(crate) fn combineRawData<'a>(
    targets: &[Allele],
    rows: impl IntoIterator<Item = (&'a [Allele], &'a str)>,
) -> HtsResult<String> {
    let mut histograms = vec![Histogram::default(); targets.len()];
    for (alleles, raw) in rows {
        parseRawDataString(alleles, raw, targets, &mut histograms)?;
    }
    makeCombinedAnnotationString(
        targets, |a| targets.iter().position(|v| v == a), &histograms,
    )
}

pub(crate) fn finalizeRawData(
    test: Test,
    vc: &VariantContext,
    originalVC: &VariantContext,
    warn: &mut impl FnMut(&str),
) -> HtsResult<Option<(String, String)>> {
    let key = test.getPrimaryRawKey();
    if !vc.hasAttribute(key) {
        return Ok(None);
    }
    let Some(raw) = vc.getAttributeAsString(key, "") else {
        return Ok(None);
    };
    let original = originalVC.getAlleles();
    let mut histograms = vec![Histogram::default(); original.len()];
    parseRawDataString(original, &raw, original, &mut histograms)?;
    if original.len() <= 1 {
        return Ok(None);
    }
    let lookup = |a: &Allele| original.iter().position(|v| v == a);
    let mut output = String::new();
    for a in vc.getAlternateAlleles() {
        if !output.is_empty() {
            output.push(',');
        }
        let index = lookup(a);
        if index.is_none() {
            warn(&format!(
                "VC allele not found in annotation alleles -- maybe there was trimming?  Allele {} will be marked as missing.",
                a.getDisplayString()
            ));
        }
        match index.and_then(|i| histograms[i].median()) {
            Some(value) => output.push_str(&formatThreeDecimals(value)),
            None => output.push('.'),
        }
    }
    Ok(Some((output, makeCombinedAnnotationString(vc.getAlleles(), lookup, &histograms)?)))
}
