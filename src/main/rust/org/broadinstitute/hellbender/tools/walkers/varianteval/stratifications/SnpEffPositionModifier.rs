use super::{
    snp_eff_util::{isSubTypeOf, EffectType},
    strat::annotation,
    HtsResult, VC,
};
const EFFECT_KEY: &str = "SNPEFF_EFFECT";
pub(super) const ALL: [&str; 5] = [
    "GENE",
    "CODING_REGION",
    "SPLICE_SITE",
    "STOP_GAINED",
    "STOP_LOST",
];

pub(super) fn getRelevantStates(eval: Option<&VC>) -> HtsResult<[Option<&'static str>; 3]> {
    let Some(name) = eval
        .filter(|v| v.isVariant())
        .and_then(|vc| annotation(vc, EFFECT_KEY))
    else {
        return Ok([None; 3]);
    };
    let effect=EffectType::valueOf(&name).ok_or_else(|| crate::queryname_sam::exception(
        "java.lang.IllegalArgumentException",
        format!("No enum constant org.broadinstitute.hellbender.tools.walkers.varianteval.util.SnpEffUtil.EffectType.{name}")))?;
    let is = |parent| isSubTypeOf(effect, parent);
    // The two stop states and the splice state are disjoint subtrees.
    let specific = if is(EffectType::STOP_GAINED) {
        Some(ALL[3])
    } else if is(EffectType::STOP_LOST) {
        Some(ALL[4])
    } else if is(EffectType::SPLICE_SITE_ACCEPTOR) || is(EffectType::SPLICE_SITE_DONOR) {
        Some(ALL[2])
    } else {
        None
    };
    Ok([
        is(EffectType::EXON).then_some(ALL[0]),
        is(EffectType::CDS).then_some(ALL[1]),
        specific,
    ])
}
