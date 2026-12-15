//! Base-quality histogram by likelihood allele, in increasing quality order.
#![allow(non_snake_case)]
use crate::{
    base_quality::BaseQuality,
    gatk_vcf_constants::BASE_QUAL_HISTOGRAM_KEY,
    per_allele_annotation::{Likelihoods, PerAlleleAnnotation, Variant},
    reference_types::HtsResult,
};
use std::collections::BTreeMap;

pub const KEY: &str = BASE_QUAL_HISTOGRAM_KEY;

pub fn getKeyNames() -> [&'static str; 1] {
    [KEY]
}

pub fn annotate(
    env: &mut jni::JNIEnv,
    vc: &Variant,
    likelihoods: Option<&Likelihoods>,
) -> HtsResult<Option<(&'static str, Vec<i32>)>> {
    let Some(likelihoods) = likelihoods else {
        return Ok(None);
    };
    let values = BaseQuality.valuesByAllele(env, vc, likelihoods)?;
    // Each group contains the quality followed by one count per matrix row.
    // This annotation uses likelihood order even when VC order differs.
    let mut histogram = BTreeMap::new();
    for (allele, qualities) in values.iter().enumerate() {
        for &quality in qualities {
            let counts = histogram.entry(quality).or_insert_with(|| vec![0i32; values.len()]);
            counts[allele] += 1;
        }
    }
    let mut output = Vec::with_capacity(histogram.len() * (values.len() + 1));
    for (quality, counts) in histogram {
        output.push(quality);
        output.extend(counts);
    }
    Ok(Some((KEY, output)))
}
