use super::{evaluator::rate, *};
use crate::{annotation_utils_native::formatTwoDecimals as dec, base_utils::isTransition};
pub(super) const ANALYSIS: super::analysis::Analysis = super::analysis::Analysis {
    name: "",
    description: "Ti/Tv Variant Evaluator",
    fields: super::analysis::Fields::DataPoints(&[
        super::data_point::DataPoint::new("nTi", "%d", "number of transition loci"),
        super::data_point::DataPoint::new("nTv", "%d", "number of transversion loci"),
        super::data_point::DataPoint::new("tiTvRatio", "%.2f", "the transition to transversion ratio"),
        super::data_point::DataPoint::new("nTiInComp", "%d", "number of comp transition sites"),
        super::data_point::DataPoint::new("nTvInComp", "%d", "number of comp transversion sites"),
        super::data_point::DataPoint::new("TiTvRatioStandard", "%.2f", "the transition to transversion ratio for comp sites"),
        super::data_point::DataPoint::new("nTiDerived", "%d", "number of derived transition loci"),
        super::data_point::DataPoint::new("nTvDerived", "%d", "number of derived transversion loci"),
        super::data_point::DataPoint::new("tiTvDerivedRatio", "%.2f", "the derived transition to transversion ratio"),
    ]),
};
#[derive(Default)]
pub(super) struct TiTvVariantEvaluator {
    nTi: i64,
    nTv: i64,
    nTiInComp: i64,
    nTvInComp: i64,
    nTiDerived: i64,
    nTvDerived: i64,
}
impl TiTvVariantEvaluator {
    fn updateTiTv(&mut self, vc: &VC, standard: bool) -> HtsResult<()> {
        if vc.isSNP() && vc.isBiallelic() && vc.isPolymorphicInSamples().map_err(user)? {
            let alt = vc.getAlternateAlleles()[0].getBases()[0];
            match (standard, isTransition(vc.getReference().getBases()[0], alt)) {
                (true, true) => self.nTiInComp += 1,
                (true, false) => self.nTvInComp += 1,
                (false, true) => self.nTi += 1,
                (false, false) => self.nTv += 1,
            }
            if let Some(aa) = vc
                .getAttributeAsString("ANCESTRALALLELE", None)
                .filter(|s| s != ".")
            {
                let first = *aa.as_bytes().first().ok_or("Empty ANCESTRALALLELE")?;
                if isTransition(first.to_ascii_uppercase(), alt) {
                    self.nTiDerived += 1;
                } else {
                    self.nTvDerived += 1;
                }
            }
        }
        Ok(())
    }
    pub fn update2(&mut self, eval: Option<&VC>, comp: Option<&VC>) -> HtsResult<()> {
        if let Some(eval) = eval {
            self.updateTiTv(eval, false)?;
        }
        if let Some(comp) = comp {
            self.updateTiTv(comp, true)?;
        }
        Ok(())
    }
    pub fn tiTvRatio(&self) -> f64 {
        rate(self.nTi, self.nTv)
    }
    pub fn finalizeEvaluation(&self) -> Vec<String> {
        [
            (self.nTi, self.nTv),
            (self.nTiInComp, self.nTvInComp),
            (self.nTiDerived, self.nTvDerived),
        ]
        .into_iter()
        .flat_map(|(t, v)| [t.to_string(), v.to_string(), dec(rate(t, v))])
        .collect()
    }
}
