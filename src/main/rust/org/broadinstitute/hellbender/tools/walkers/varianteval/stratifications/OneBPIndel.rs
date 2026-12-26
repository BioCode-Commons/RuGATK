use super::*;
pub(super) const ALL: [&str; 3] = ["all", "one.bp", "two.plus.bp"];
pub(super) fn getRelevantStates(eval: Option<&VC>) -> [Option<&'static str>; 3] {
    let Some(vc) = eval.filter(|v| v.isIndel()) else {
        return ALL.map(Some);
    };
    let reference = vc.getReference().length();
    let long = vc
        .getAlternateAlleles()
        .iter()
        .any(|a| (a.length() - reference).abs() > 1);
    [Some(ALL[0]), Some(ALL[if long { 2 } else { 1 }]), None]
}
