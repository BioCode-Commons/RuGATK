use super::VariantEvalArgumentCollection;
pub(super) const NONE: &str = "none";

pub(super) fn states(options: &VariantEvalArgumentCollection) -> Vec<String> {
    let comps = &options.tracks[options.nEval..];
    if comps.is_empty() {
        return vec![NONE.to_owned()];
    }
    comps.iter().map(|track| track.name.to_owned()).collect()
}

pub(super) fn getRelevantStates(name: Option<&str>) -> [Option<&str>; 2] {
    [Some(name.unwrap_or(NONE)), None]
}
