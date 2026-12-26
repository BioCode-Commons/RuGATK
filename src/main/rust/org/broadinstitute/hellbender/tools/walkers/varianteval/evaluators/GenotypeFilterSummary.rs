use super::*;
pub(super) const COLUMNS: &[(&str, &str)] =
    &[("nCalledNotFiltered", "%d"), ("nNoCallOrFiltered", "%d")];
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
