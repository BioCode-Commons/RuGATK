//! Allele-specific filter decoding, merging, and encoding.
#![allow(non_snake_case)]
use crate::{
    annotation_utils as annotations,
    gatk_vcf_constants::{AS_FILTER_STATUS_KEY, SITE_LEVEL_FILTERS},
    java_stack_trace::Site,
    numt_diagnostics::native_error,
    reference_types::HtsResult,
};
use jni::{
    objects::{JObject, JString},
    JNIEnv,
};
pub(crate) fn decodeASFilters(env: &mut JNIEnv, vc: &JObject) -> HtsResult<Vec<Vec<String>>> {
    let info = env
        .call_method(
            vc,
            "getCommonInfo",
            "()Lhtsjdk/variant/variantcontext/CommonInfo;",
            &[],
        )?
        .l()?;
    let key = env.new_string(AS_FILTER_STATUS_KEY)?;
    let empty = env.new_string("")?;
    let s = JString::from(
        env.call_method(
            info,
            "getAttributeAsString",
            "(Ljava/lang/String;Ljava/lang/String;)Ljava/lang/String;",
            &[(&key).into(), (&empty).into()],
        )?
        .l()?,
    );
    let raw: String = env.get_string(&s)?.into();
    annotations::decodeAnyASListWithRawDelim(env, &raw)?
        .into_iter()
        .map(|v| {
            Ok(annotations::decodeAnyASList(env, &v)?
                .into_iter()
                .map(|x| x.trim_matches(|c| c <= '\u{20}').to_owned())
                .collect())
        })
        .collect()
}
fn encodeASFilters(value: &[Vec<String>]) -> String {
    let rows = value
        .iter()
        .map(|v| annotations::encodeStringList(v))
        .collect::<Vec<_>>();
    annotations::encodeAnyASListWithRawDelim(&rows)
}
fn addAlleleFilters(current: &[String], new_filters: &[String]) -> Vec<String> {
    if new_filters.is_empty() {
        return current.to_vec();
    }
    if current.is_empty() || (current.len() == 1 && current[0] == SITE_LEVEL_FILTERS) {
        return new_filters.to_vec();
    }
    let mut merged = Vec::new();
    for filter in current.iter().chain(new_filters) {
        if !merged.contains(filter) {
            merged.push(filter.clone());
        }
    }
    merged
}
pub(crate) fn getMergedASFilterString(
    env: &mut JNIEnv,
    vc: &JObject,
    isFiltered: &[bool],
    filterName: &str,
) -> HtsResult<String> {
    let alleleFilters = decodeASFilters(env, vc)?;
    if isFiltered.len() != alleleFilters.len() {
        return Err(native_error(env,"java.lang.IllegalArgumentException","java/lang/IllegalArgumentException","lists are not the same size",
          &[Site::new("org.broadinstitute.hellbender.utils.Utils","validateArg","Utils.java",798),Site::new("org.broadinstitute.hellbender.tools.walkers.mutect.filtering.AlleleFilterUtils","getMergedASFilterString","AlleleFilterUtils.java",49)])?);
    }
    let name = filterName.to_owned();
    let updated = alleleFilters
        .into_iter()
        .zip(isFiltered)
        .map(|(filters, pass)| {
            if *pass {
                addAlleleFilters(&filters, std::slice::from_ref(&name))
            } else {
                filters
            }
        })
        .collect::<Vec<_>>();
    Ok(encodeASFilters(&updated))
}
