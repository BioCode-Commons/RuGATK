//! Family.java and the set of family members used for VariantEval subsetting.
use super::evaluator::Module;
use crate::sample_db::SampleDB;

pub(super) const ALL: &str = "all";
pub(super) type Families = Vec<(String, Vec<String>)>;

pub(super) fn getFamilyNamesForEvaluation(db: &SampleDB) -> Families {
    db.getFamilies(None).into_iter().map(|(id, members)| {
        (id.to_owned(), members.into_iter().map(|sample| sample.id.clone()).collect())
    }).collect()
}
pub(super) fn states(families: &Families) -> Vec<String> {
    let mut states = families.iter().map(|(id, _)| id.clone()).collect::<Vec<_>>();
    if !states.iter().any(|s| s == ALL) { states.push(ALL.to_owned()); }
    states
}
pub(super) fn getRelevantStates(name: &str) -> [Option<&str>; 2] {
    [Some(name), None]
}
pub(super) fn getIncompatibleEvaluators() -> [Module; 1] {
    [Module::VariantSummary]
}
