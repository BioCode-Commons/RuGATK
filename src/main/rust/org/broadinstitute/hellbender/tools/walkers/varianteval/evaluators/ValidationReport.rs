use super::*;
use crate::annotation_utils_native::formatTwoDecimals as dec;
pub(super) const ANALYSIS: super::analysis::Analysis = super::analysis::Analysis {
    name: "",
    description: "Assess site accuracy and sensitivity of callset against follow-up validation assay",
    fields: super::analysis::Fields::DataPoints(&[
        super::data_point::DataPoint::new("nComp", "%d", "nComp"),
        super::data_point::DataPoint::new("TP", "%d", "TP"),
        super::data_point::DataPoint::new("FP", "%d", "FP"),
        super::data_point::DataPoint::new("FN", "%d", "FN"),
        super::data_point::DataPoint::new("TN", "%d", "TN"),
        super::data_point::DataPoint::new("sensitivity", "%.2f", "Sensitivity"),
        super::data_point::DataPoint::new("specificity", "%.2f", "Specificity"),
        super::data_point::DataPoint::new("PPV", "%.2f", "PPV"),
        super::data_point::DataPoint::new("FDR", "%.2f", "FDR"),
        super::data_point::DataPoint::new("CompMonoEvalNoCall", "%d", "CompMonoEvalNoCall"),
        super::data_point::DataPoint::new("CompMonoEvalFiltered", "%d", "CompMonoEvalFiltered"),
        super::data_point::DataPoint::new("CompMonoEvalMono", "%d", "CompMonoEvalMono"),
        super::data_point::DataPoint::new("CompMonoEvalPoly", "%d", "CompMonoEvalPoly"),
        super::data_point::DataPoint::new("CompPolyEvalNoCall", "%d", "CompPolyEvalNoCall"),
        super::data_point::DataPoint::new("CompPolyEvalFiltered", "%d", "CompPolyEvalFiltered"),
        super::data_point::DataPoint::new("CompPolyEvalMono", "%d", "CompPolyEvalMono"),
        super::data_point::DataPoint::new("CompPolyEvalPoly", "%d", "CompPolyEvalPoly"),
        super::data_point::DataPoint::new("CompFiltered", "%d", "CompFiltered"),
        super::data_point::DataPoint::new("nDifferentAlleleSites", "%d", "Eval and comp have different alleles"),
    ]),
};
#[derive(Default)]
pub(super) struct ValidationReport {
    counts: [[i64; 4]; 4],
}
const NO_CALL: usize = 0;
const FILTERED: usize = 1;
const MONO: usize = 2;
const POLY: usize = 3;
impl ValidationReport {
    fn calcSiteStatus(vc: Option<&VC>) -> HtsResult<usize> {
        let Some(vc) = vc else { return Ok(NO_CALL) };
        if vc.isFiltered() {
            return Ok(FILTERED);
        }
        if vc.isMonomorphicInSamples().map_err(user)? {
            return Ok(MONO);
        }
        if vc.hasGenotypes() || !vc.hasAttribute("AC") || vc.getNAlleles() > 2 {
            return Ok(POLY);
        }
        Ok(if vc.getAttributeAsInt("AC", 0).map_err(user)? > 0 {
            POLY
        } else {
            MONO
        })
    }
    pub fn update2(&mut self, eval: Option<&VC>, comp: &VC, samples: &[String]) -> HtsResult<()> {
        let status = Self::calcSiteStatus(eval)?;
        let subset;
        let comp = if comp.hasGenotypes()
            && !samples.is_empty()
            && comp.hasGenotypesForSamples(samples).map_err(user)?
        {
            subset = comp
                .subContextFromSamplesWithAlleles(samples, false)
                .map_err(user)?;
            &subset
        } else {
            comp
        };
        self.counts[Self::calcSiteStatus(Some(comp))?][status] += 1;
        Ok(())
    }
    pub fn finalizeEvaluation(&self) -> Vec<String> {
        let mono = self.counts[MONO];
        let poly = self.counts[POLY];
        let tp = poly[POLY];
        let fp = mono[POLY];
        let tn = mono[NO_CALL] + mono[FILTERED] + mono[MONO];
        let missed = poly[NO_CALL] + poly[FILTERED] + poly[MONO];
        let filtered = self.counts[FILTERED].iter().sum::<i64>();
        let n = tp + fp + tn + missed + filtered;
        let mut values = vec![
            n.to_string(),
            tp.to_string(),
            fp.to_string(),
            missed.to_string(),
            tn.to_string(),
            dec(100. * tp as f64 / (tp + missed) as f64),
            dec(if tn + fp > 0 {
                100. * tn as f64 / (tn + fp) as f64
            } else {
                100.
            }),
            dec(100. * tp as f64 / (tp + fp) as f64),
            dec(100. * fp as f64 / (tp + fp) as f64),
        ];
        // REQUIRE_IDENTICAL_ALLELES is false in GATK 4.7.0.0.
        values.extend(
            mono.into_iter()
                .chain(poly)
                .chain([filtered, 0])
                .map(|n| n.to_string()),
        );
        values
    }
}
