use super::{
    evaluator::{formattedPercent, ratio},
    *,
};
use crate::{
    annotation_utils_native::{formatDecimals, formatTwoDecimals as dec},
    base_utils::isTransition,
};
use rupicard_jdk::java::{lang::math::round_f64, util::hash_map::HashMap as JavaMap};
pub(super) const ANALYSIS: super::analysis::Analysis = super::analysis::Analysis {
    name: "",
    description: "1000 Genomes Phase I summary of variants table",
    fields: super::analysis::Fields::DataPoints(&[
        super::data_point::DataPoint::new("nSamples", "%d", "Number of samples"),
        super::data_point::DataPoint::new("nProcessedLoci", "%d", "Number of processed loci"),
        super::data_point::DataPoint::new("nSNPs", "%d", "Number of SNPs"),
        super::data_point::DataPoint::new("TiTvRatio", "%.2f", "Overall TiTv ratio"),
        super::data_point::DataPoint::new("SNPNoveltyRate", "%s", "SNP Novelty Rate"),
        super::data_point::DataPoint::new("nSNPsPerSample", "%d", "Mean number of SNPs per individual"),
        super::data_point::DataPoint::new("TiTvRatioPerSample", "%.2f", "Mean TiTv ratio per individual"),
        super::data_point::DataPoint::new("SNPDPPerSample", "%.1f", "Mean depth of coverage per sample at SNPs"),
        super::data_point::DataPoint::new("nIndels", "%d", "Number of Indels"),
        super::data_point::DataPoint::new("IndelNoveltyRate", "%s", "Indel Novelty Rate"),
        super::data_point::DataPoint::new("nIndelsPerSample", "%d", "Mean number of Indels per individual"),
        super::data_point::DataPoint::new("IndelDPPerSample", "%.1f", "Mean depth of coverage per sample at Indels"),
        super::data_point::DataPoint::new("nSVs", "%d", "Number of SVs"),
        super::data_point::DataPoint::new("SVNoveltyRate", "%s", "SV Novelty Rate"),
        super::data_point::DataPoint::new("nSVsPerSample", "%d", "Mean number of SVs per individual"),
    ]),
};
const SNP: usize = 0;
const INDEL: usize = 1;
const CNV: usize = 2;
#[derive(Default)]
struct TypeSampleMap {
    counts: [i64; 3],
    depth: [i64; 3],
    transitions: i64,
    transversions: i64,
}
impl TypeSampleMap {
    fn inc(&mut self, kind: usize, depth: bool, transition: Option<bool>) {
        self.counts[kind] += 1;
        self.depth[kind] += i64::from(depth);
        match transition {
            Some(true) => self.transitions += 1,
            Some(false) => self.transversions += 1,
            None => (),
        }
    }
    fn ratioValue(&self) -> f64 {
        ratio(self.transitions, self.transversions)
    }
}
#[derive(Default)]
pub(super) struct VariantSummary {
    all: TypeSampleMap,
    known: [i64; 3],
    sample: std::collections::HashMap<String, TypeSampleMap>,
}
impl VariantSummary {
    fn getType(vc: &VC) -> Option<usize> {
        match vc.getType() {
            VariantType::SNP => Some(SNP),
            VariantType::SYMBOLIC => Some(CNV),
            VariantType::INDEL => Some(
                if vc
                    .getAlternateAlleles()
                    .iter()
                    .any(|a| (a.length() - vc.getReference().length()).abs() > 50)
                {
                    CNV
                } else {
                    INDEL
                },
            ),
            _ => None,
        }
    }
    pub fn update2(&mut self, eval: &VC, comp: Option<&VC>) -> HtsResult<()> {
        let Some(kind) = Self::getType(eval) else {
            return Ok(());
        };
        let transition = (kind == SNP && eval.isBiallelic()).then(|| {
            isTransition(
                eval.getReference().getBases()[0],
                eval.getAlternateAlleles()[0].getBases()[0],
            )
        });
        self.all.inc(kind, eval.hasAttribute("DP"), transition);
        self.known[kind] += i64::from(comp.is_some());
        for g in eval.getGenotypes().iterator().map_err(user)? {
            if !g.isNoCall() && !g.isHomRef() {
                let name = g.getSampleName().ok_or("Genotype without sample")?;
                self.sample
                    .entry(name.to_owned())
                    .or_default()
                    .inc(kind, g.hasDP(), transition);
            }
        }
        Ok(())
    }
    fn noveltyRate(&self, t: usize) -> String {
        formattedPercent(self.all.counts[t] - self.known[t], self.all.counts[t])
    }
    pub fn finalizeEvaluation(&self, processed: i64, samples: &[String]) -> HtsResult<Vec<String>> {
        let n = samples.len();
        let mut order = JavaMap::<String, ()>::withCapacity(n as i32)
            .map_err(|_| user("Invalid sample count"))?;
        for s in samples {
            order.put(s.clone(), ()).map_err(user)?;
        }
        order.put("ALL".into(), ()).map_err(user)?;
        let mut ratioTotal = 0.0;
        for s in order.keySet().map_err(user)? {
            if s != "ALL" {
                if let Some(c) = self.sample.get(s) {
                    ratioTotal += c.ratioValue();
                }
            }
        }
        let mean = |t: usize, depth: bool| {
            let count = self
                .sample
                .values()
                .map(|row| if depth { row.depth[t] } else { row.counts[t] })
                .sum::<i64>();
            if n == 0 {
                0
            } else {
                round_f64(count as f64 / n as f64)
            }
        };
        Ok(vec![
            n.to_string(),
            processed.to_string(),
            self.all.counts[SNP].to_string(),
            dec(self.all.ratioValue()),
            self.noveltyRate(SNP),
            mean(SNP, false).to_string(),
            dec(ratioTotal / n.max(1) as f64),
            formatDecimals::<1>(mean(SNP, true) as f64),
            self.all.counts[INDEL].to_string(),
            self.noveltyRate(INDEL),
            mean(INDEL, false).to_string(),
            formatDecimals::<1>(mean(INDEL, true) as f64),
            self.all.counts[CNV].to_string(),
            self.noveltyRate(CNV),
            mean(CNV, false).to_string(),
        ])
    }
}
