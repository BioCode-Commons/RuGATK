use super::{arguments::Track, VariantType, VC};
pub(super) const ALL: [&str; 3] = ["all", "known", "novel"];

pub(super) fn isKnown(eval: Option<&VC>, inputs: &[Track], records: &[Vec<VC>]) -> bool {
    let Some(vc) = eval else { return false };
    // The original lookup includes filtered known sites. A reference call
    // matches any type. Test membership without materializing a second set.
    let kind = vc.getType();
    inputs.iter().zip(records).any(|(track, group)| {
        track.known
            && group
                .iter()
                .any(|other| kind == VariantType::NO_VARIATION || kind == other.getType())
    })
}
pub(super) fn getRelevantStates(known: bool) -> [Option<&'static str>; 2] {
    [Some("all"), Some(if known { "known" } else { "novel" })]
}
