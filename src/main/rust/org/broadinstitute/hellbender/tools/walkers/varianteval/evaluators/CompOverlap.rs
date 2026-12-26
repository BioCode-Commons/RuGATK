use super::{evaluator::rate, *};
use crate::annotation_utils_native::formatTwoDecimals as dec;
pub(super) const ANALYSIS: super::analysis::Analysis = super::analysis::Analysis {
    name: "",
    description: "The overlap between eval and comp sites",
    fields: super::analysis::Fields::DataPoints(&[
        super::data_point::DataPoint::new("nEvalVariants", "%d", "number of eval variant sites"),
        super::data_point::DataPoint::new("novelSites", "%d", "number of eval sites outside of comp sites"),
        super::data_point::DataPoint::new("nVariantsAtComp", "%d", "number of eval sites at comp sites"),
        super::data_point::DataPoint::new("compRate", "%.2f", "percentage of eval sites at comp sites"),
        super::data_point::DataPoint::new("nConcordant", "%d", "number of concordant sites"),
        super::data_point::DataPoint::new("concordantRate", "%.2f", "the concordance rate"),
    ]),
};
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
