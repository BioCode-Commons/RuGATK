use super::VariantEvalArgumentCollection;

pub(super) fn states(options: &VariantEvalArgumentCollection) -> Vec<String> {
    // A merged evaluation uses the first input's display name.
    let tracks = &options.tracks[..options.nEval];
    tracks
        .iter()
        .take(if options.merge { 1 } else { tracks.len() })
        .map(|t| t.name.to_owned())
        .collect()
}
pub(super) fn getRelevantStates(name: &str) -> [Option<&str>; 2] {
    [Some(name), None]
}
