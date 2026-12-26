use super::{evaluator::rate, *};
use crate::annotation_utils_native::formatTwoDecimals as dec;
pub(super) const COLUMNS: &[(&str, &str)] = &[
    ("nEvalVariants", "%d"),
    ("novelSites", "%d"),
    ("nVariantsAtComp", "%d"),
    ("compRate", "%.2f"),
    ("nConcordant", "%d"),
    ("concordantRate", "%.2f"),
];
#[derive(Default)]
pub(super) struct CompOverlap {
    nEvalVariants: i64,
    nVariantsAtComp: i64,
    nConcordant: i64,
}
impl CompOverlap {
    fn discordantP(eval: &VC, comp: &VC) -> bool {
        eval.getAlleles()
            .iter()
            .any(|a| !comp.hasAlleleWithReferenceState(a, true))
    }
    pub fn update2(&mut self, eval: Option<&VC>, comp: Option<&VC>) -> HtsResult<()> {
        let Some(eval) = eval else { return Ok(()) };
        if eval.isPolymorphicInSamples().map_err(user)? {
            self.nEvalVariants += 1;
            if let Some(comp) = comp.filter(|vc| !vc.isFiltered()) {
                self.nVariantsAtComp += 1;
                if !Self::discordantP(eval, comp) {
                    self.nConcordant += 1;
                }
            }
        }
        Ok(())
    }
    pub fn concordantRate(&self) -> f64 {
        100. * rate(self.nConcordant, self.nVariantsAtComp)
    }
    pub fn finalizeEvaluation(&self) -> Vec<String> {
        vec![
            self.nEvalVariants.to_string(),
            (self.nEvalVariants - self.nVariantsAtComp).to_string(),
            self.nVariantsAtComp.to_string(),
            dec(100. * rate(self.nVariantsAtComp, self.nEvalVariants)),
            self.nConcordant.to_string(),
            dec(self.concordantRate()),
        ]
    }
}
