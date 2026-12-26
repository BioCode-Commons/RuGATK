use super::evaluator::Module;
pub(super) const ALL: &str = "all";

pub(super) fn states(samples: &[String]) -> Vec<String> {
    let mut states = samples.to_vec();
    // getSampleNamesForStratification uses a LinkedHashSet.
    if !states.iter().any(|sample| sample == ALL) {
        states.push(ALL.to_owned());
    }
    states
}
pub(super) fn getRelevantStates(name: &str) -> [Option<&str>; 2] {
    [Some(name), None]
}
pub(super) fn getIncompatibleEvaluators() -> [Module; 1] {
    [Module::VariantSummary]
}
