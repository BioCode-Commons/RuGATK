use super::VC;
pub(super) const ALL: [&str; 3] = ["called", "filtered", "raw"];

pub(super) fn getRelevantStates(eval: Option<&VC>) -> [Option<&'static str>; 2] {
    [
        Some("raw"),
        eval.map(|vc| {
            if vc.isFiltered() {
                "filtered"
            } else {
                "called"
            }
        }),
    ]
}
