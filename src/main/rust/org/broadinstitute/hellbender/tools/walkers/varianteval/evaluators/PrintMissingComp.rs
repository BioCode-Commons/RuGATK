use super::*;
pub(super) const COLUMNS: &[(&str, &str)] = &[("nMissing", "%d")];
#[derive(Default)]
pub(super) struct PrintMissingComp {
    nMissing: i64,
}
impl PrintMissingComp {
    pub fn update2(&mut self, eval: Option<&VC>, comp: Option<&VC>) {
        if comp.is_some_and(|v| !v.isFiltered() && v.isSNP()) && !eval.is_some_and(VC::isSNP) {
            self.nMissing += 1;
        }
    }
    pub fn finalizeEvaluation(&self) -> Vec<String> {
        vec![self.nMissing.to_string()]
    }
}
