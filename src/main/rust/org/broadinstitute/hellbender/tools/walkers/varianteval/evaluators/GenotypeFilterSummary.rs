use super::*;
pub(super) const ANALYSIS: super::analysis::Analysis = super::analysis::Analysis {
    name: "",
    description: "Counts called and filtered genotypes across samples",
    fields: super::analysis::Fields::DataPoints(&[
        super::data_point::DataPoint::new("nCalledNotFiltered", "%d", "Number of Called Genotypes"),
        super::data_point::DataPoint::new("nNoCallOrFiltered", "%d", "Number of No-Call Genotypes"),
    ]),
};
#[derive(Default)]
pub(super) struct GenotypeFilterSummary {
    nCalledNotFiltered: i64,
    nNoCallOrFiltered: i64,
}
impl GenotypeFilterSummary {
    pub fn update1(&mut self, eval: &VC) -> HtsResult<()> {
        for g in eval.getGenotypes().iterator().map_err(user)? {
            if g.isCalled() && !g.isFiltered() {
                self.nCalledNotFiltered += 1;
            } else if g.isNoCall() || g.isFiltered() {
                self.nNoCallOrFiltered += 1;
            }
        }
        Ok(())
    }
    pub fn finalizeEvaluation(&self) -> Vec<String> {
        vec![
            self.nCalledNotFiltered.to_string(),
            self.nNoCallOrFiltered.to_string(),
        ]
    }
}
