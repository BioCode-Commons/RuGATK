use super::*;
pub(super) const ANALYSIS: super::analysis::Analysis = super::analysis::Analysis {
    name: "PrintMissingComp",
    description: "count the number of comp SNP sites that are not in eval",
    fields: super::analysis::Fields::DataPoints(&[
        super::data_point::DataPoint::new("nMissing", "%d", "number of comp SNP sites outside of eval sites"),
    ]),
};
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
