use super::*;
use crate::annotation_utils_native::formatDecimals;
pub(super) const ANALYSIS: super::analysis::Analysis = super::analysis::Analysis {
    name: "",
    description: "Computes different estimates of theta based on variant sites and genotypes",
    fields: super::analysis::Fields::DataPoints(&[
        super::data_point::DataPoint::new("avgVarAF", "%.8f", "Average variant allele fraction over all variant sites"),
        super::data_point::DataPoint::new("totalCalledSites", "%d", "Number of called sites over all variant sites;"),
        super::data_point::DataPoint::new("totalHetSites", "%d", "Number of called heterozygous sites;"),
        super::data_point::DataPoint::new("totalHomVarSites", "%d", "Number of called homozygous variant sites;"),
        super::data_point::DataPoint::new("totalHomRefSites", "%d", "Number of called homozygous reference sites;"),
    ]),
};
#[derive(Default)]
pub(super) struct VariantAFEvaluator {
    sumVariantAFs: f64,
    totalCalledSites: i32,
    totalHetSites: i32,
    totalHomVarSites: i32,
    totalHomRefSites: i32,
}
impl VariantAFEvaluator {
    pub fn update1(&mut self, vc: &VC) -> HtsResult<()> {
        if !vc.isSNP() {
            return Ok(());
        }
        for g in vc.getGenotypes().iterator().map_err(user)? {
            if g.isNoCall() {
                continue;
            }
            if g.getPloidy() != 2 {
                return Err(user("Bad input: This tool only works with ploidy 2"));
            }
            self.totalCalledSites = self.totalCalledSites.wrapping_add(1);
            let n = g.countAllele(vc.getReference());
            self.sumVariantAFs += (2.0 - f64::from(n)) / 2.0;
            self.totalHetSites = self.totalHetSites.wrapping_add(i32::from(n == 1));
            self.totalHomVarSites = self.totalHomVarSites.wrapping_add(i32::from(n == 0));
            self.totalHomRefSites = self.totalHomRefSites.wrapping_add(i32::from(n == 2));
        }
        if !vc.hasGenotypes() {
            self.totalCalledSites = self.totalCalledSites.wrapping_add(1);
            self.sumVariantAFs += vc
                .getAttributeAsDouble("AF", 0.0)
                .map_err(|e| crate::queryname_sam::exception(e.className(), e))?;
        }
        Ok(())
    }
    pub fn finalizeEvaluation(&self) -> Vec<String> {
        let avgVarAF = if self.totalCalledSites == 0 {
            0.
        } else {
            self.sumVariantAFs / f64::from(self.totalCalledSites)
        };
        vec![
            formatDecimals::<8>(avgVarAF),
            self.totalCalledSites.to_string(),
            self.totalHetSites.to_string(),
            self.totalHomVarSites.to_string(),
            self.totalHomRefSites.to_string(),
        ]
    }
}
