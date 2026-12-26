use super::*;
pub(super) const ALL: [&str; 3] = ["all", "is.repeat", "not.repeat"];
pub(super) fn getRelevantStates(
    eval: Option<&VC>,
    bases: &[u8],
) -> HtsResult<[Option<&'static str>; 3]> {
    let Some(vc) = eval.filter(|v| v.isIndel()) else {
        return Ok(ALL.map(Some));
    };
    let repeat = crate::gatk_variant_context_utils_native::isTandemRepeat(vc, bases)?;
    Ok([Some(ALL[0]), Some(ALL[if repeat { 1 } else { 2 }]), None])
}
