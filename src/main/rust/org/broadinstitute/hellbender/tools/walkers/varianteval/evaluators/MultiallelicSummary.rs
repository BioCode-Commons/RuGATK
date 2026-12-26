use super::*;
use crate::{annotation_utils_native::formatDecimals, base_utils::isTransition};
pub(super) const ANALYSIS: super::analysis::Analysis = super::analysis::Analysis {
    name: "",
    description: "Evaluation summary for multi-allelic variants",
    fields: super::analysis::Fields::DataPoints(&[
        super::data_point::DataPoint::new("nProcessedLoci", "%d", "Number of processed loci"),
        super::data_point::DataPoint::new("nSNPs", "%d", "Number of SNPs"),
        super::data_point::DataPoint::new("nMultiSNPs", "%d", "Number of multi-allelic SNPs"),
        super::data_point::DataPoint::new("processedMultiSnpRatio", "%.5f", "% processed sites that are multi-allelic SNPs"),
        super::data_point::DataPoint::new("variantMultiSnpRatio", "%.3f", "% SNP sites that are multi-allelic"),
        super::data_point::DataPoint::new("nIndels", "%d", "Number of Indels"),
        super::data_point::DataPoint::new("nMultiIndels", "%d", "Number of multi-allelic Indels"),
        super::data_point::DataPoint::new("processedMultiIndelRatio", "%.5f", "% processed sites that are multi-allelic Indels"),
        super::data_point::DataPoint::new("variantMultiIndelRatio", "%.3f", "% Indel sites that are multi-allelic"),
        super::data_point::DataPoint::new("nTi", "%d", "Number of Transitions"),
        super::data_point::DataPoint::new("nTv", "%d", "Number of Transversions"),
        super::data_point::DataPoint::new("TiTvRatio", "%.2f", "Overall TiTv ratio"),
        super::data_point::DataPoint::new("knownSNPsPartial", "%d", "Multi-allelic SNPs partially known"),
        super::data_point::DataPoint::new("knownSNPsComplete", "%d", "Multi-allelic SNPs completely known"),
        super::data_point::DataPoint::new("SNPNoveltyRate", "", "Multi-allelic SNP Novelty Rate"),
    ]),
};
#[derive(Default)]
pub(super) struct MultiallelicSummary {
    nSNPs: i64,
    nMultiSNPs: i64,
    pub nIndels: i64,
    nMultiIndels: i64,
    nTi: i64,
    nTv: i64,
    knownSNPsPartial: i64,
    knownSNPsComplete: i64,
}
impl MultiallelicSummary {
    pub fn update2(&mut self, eval: &VC, comp: Option<&VC>) {
        if eval.isSNP() {
            self.nSNPs += 1;
            if !eval.isBiallelic() {
                self.nMultiSNPs += 1;
                self.calculatePairwiseTiTv(eval);
                if let Some(comp) = comp {
                    self.calculateSNPPairwiseNovelty(eval, comp);
                }
            }
        } else if eval.isIndel() {
            self.nIndels += 1;
            if !eval.isBiallelic() {
                self.nMultiIndels += 1;
            }
        }
    }
    fn calculatePairwiseTiTv(&mut self, eval: &VC) {
        for alt in eval.getAlternateAlleles() {
            if isTransition(eval.getReference().getBases()[0], alt.getBases()[0]) {
                self.nTi += 1;
            } else {
                self.nTv += 1;
            }
        }
    }
    fn calculateSNPPairwiseNovelty(&mut self, eval: &VC, comp: &VC) {
        let alts = eval.getAlternateAlleles();
        let known = alts
            .iter()
            .filter(|a| comp.getAlternateAlleles().contains(a))
            .count();
        if known == alts.len() {
            self.knownSNPsComplete += 1;
        } else if known > 0 {
            self.knownSNPsPartial += 1;
        }
    }
    pub fn finalizeEvaluation(&self, processed: i64) -> Vec<String> {
        let known = self.knownSNPsPartial + self.knownSNPsComplete;
        vec![
            processed.to_string(),
            self.nSNPs.to_string(),
            self.nMultiSNPs.to_string(),
            formatDecimals::<5>(self.nMultiSNPs as f64 / processed as f64),
            formatDecimals::<3>(self.nMultiSNPs as f64 / self.nSNPs as f64),
            self.nIndels.to_string(),
            self.nMultiIndels.to_string(),
            formatDecimals::<5>(self.nMultiIndels as f64 / processed as f64),
            formatDecimals::<3>(self.nMultiIndels as f64 / self.nIndels as f64),
            self.nTi.to_string(),
            self.nTv.to_string(),
            formatDecimals::<2>(self.nTi as f64 / self.nTv as f64),
            self.knownSNPsPartial.to_string(),
            self.knownSNPsComplete.to_string(),
            evaluator::formattedPercent(self.nMultiSNPs - known, self.nMultiSNPs),
        ]
    }
}
