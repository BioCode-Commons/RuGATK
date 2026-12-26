//! The standard histogram omits events beyond ten bases, including from the denominator.
use super::*;
#[derive(Default)]
pub(super) struct IndelLengthHistogram {
    counts: [i64; 21],
    nIndels: i64,
}
pub(super) const ANALYSIS: super::analysis::Analysis = super::analysis::Analysis {
    name: "",
    description: "Indel length histogram",
    fields: super::analysis::Fields::Molten(super::molten::Molten {
        field: "results",
        variableName: "Length",
        variableFormat: "%d",
        valueName: "Freq",
        valueFormat: "%.2f",
        description: "",
    }),
};
impl IndelLengthHistogram {
    pub fn update1(&mut self, vc: &VC, keep: bool) -> HtsResult<()> {
        if vc.isIndel()
            && !vc.isComplexIndel()
            && (keep || !vc.isMonomorphicInSamples().map_err(user)?)
        {
            for alt in vc.getAlternateAlleles() {
                self.updateLengthHistogram(alt.length() - vc.getReference().length())?;
            }
        }
        Ok(())
    }
    fn updateLengthHistogram(&mut self, len: i32) -> HtsResult<()> {
        if len == 0 {
            return Err("Allele size not expected to be zero for indel".into());
        }
        if (-10..=10).contains(&len) {
            self.nIndels += 1;
            self.counts[(len + 10) as usize] += 1;
        }
        Ok(())
    }
    pub fn finalizeEvaluation(&self) -> impl Iterator<Item = [String; 2]> + '_ {
        (-10..=10).filter(|&n| n != 0).map(|n| {
            [
                n.to_string(),
                crate::annotation_utils_native::formatTwoDecimals(evaluator::rate(
                    self.counts[(n + 10) as usize],
                    self.nIndels,
                )),
            ]
        })
    }
}
