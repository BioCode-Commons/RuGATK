use super::{
    evaluator::{formattedPercent as percent, formattedRatio as ratio},
    *,
};
pub(super) const ANALYSIS: super::analysis::Analysis = super::analysis::Analysis {
    name: "",
    description: "Evaluation summary for indels",
    fields: super::analysis::Fields::DataPoints(&[
        super::data_point::DataPoint::new("n_SNPs", "%d", "Number of SNPs"),
        super::data_point::DataPoint::new("n_singleton_SNPs", "%d", "Number of singleton SNPs"),
        super::data_point::DataPoint::new("n_indels", "%d", "Number of indels"),
        super::data_point::DataPoint::new("n_singleton_indels", "%d", "Number of singleton indels"),
        super::data_point::DataPoint::new("n_indels_matching_gold_standard", "%d", "Number of Indels overlapping gold standard sites"),
        super::data_point::DataPoint::new("gold_standard_matching_rate", "", "Percent of indels overlapping gold standard sites"),
        super::data_point::DataPoint::new("n_multiallelic_indel_sites", "", "Number of sites with where the number of alleles is greater than 2"),
        super::data_point::DataPoint::new("percent_of_sites_with_more_than_2_alleles", "", "Percent of indel sites that are multi-allelic"),
        super::data_point::DataPoint::new("SNP_to_indel_ratio", "", "SNP to indel ratio"),
        super::data_point::DataPoint::new("SNP_to_indel_ratio_for_singletons", "", "Singleton SNP to indel ratio"),
        super::data_point::DataPoint::new("n_novel_indels", "%d", "Number of novel indels"),
        super::data_point::DataPoint::new("indel_novelty_rate", "", "Indel novelty rate"),
        super::data_point::DataPoint::new("n_insertions", "", "Number of insertion indels"),
        super::data_point::DataPoint::new("n_deletions", "", "Number of deletion indels"),
        super::data_point::DataPoint::new("insertion_to_deletion_ratio", "", "Insertion to deletion ratio"),
        super::data_point::DataPoint::new("n_large_deletions", "", "Number of large (>10 bp) deletions"),
        super::data_point::DataPoint::new("n_large_insertions", "", "Number of large (>10 bp) insertions"),
        super::data_point::DataPoint::new("insertion_to_deletion_ratio_for_large_indels", "", "Ratio of large (>10 bp) insertions to deletions"),
        super::data_point::DataPoint::new("n_coding_indels_frameshifting", "", "Number of indels in protein-coding regions labeled as frameshift"),
        super::data_point::DataPoint::new("n_coding_indels_in_frame", "", "Number of indels in protein-coding regions not labeled as frameshift"),
        super::data_point::DataPoint::new("frameshift_rate_for_coding_indels", "", "Frameshift percent"),
        super::data_point::DataPoint::new("SNP_het_to_hom_ratio", "", "Het to hom ratio for SNPs"),
        super::data_point::DataPoint::new("indel_het_to_hom_ratio", "", "Het to hom ratio for indels"),
        super::data_point::DataPoint::new("ratio_of_1_and_2_to_3_bp_insertions", "", "ratio of 1 and 2 bp insertions to 3 bp insertions"),
        super::data_point::DataPoint::new("ratio_of_1_and_2_to_3_bp_deletions", "", "ratio of 1 and 2 bp deletions to 3 bp deletions"),
    ]),
};
#[derive(Default)]
pub(super) struct IndelSummary {
    pub n_SNPs: i64,
    n_singleton_SNPs: i64,
    pub n_indels: i64,
    n_singleton_indels: i64,
    n_indels_matching_gold_standard: i64,
    nIndelSites: i64,
    n_multiallelic_indel_sites: i64,
    n_novel_indels: i64,
    n_insertions: i64,
    n_deletions: i64,
    n_large_insertions: i64,
    n_large_deletions: i64,
    n_coding_indels_frameshifting: i64,
    n_coding_indels_in_frame: i64,
    nSNPHets: i64,
    nSNPHoms: i64,
    nIndelHets: i64,
    nIndelHoms: i64,
    insertionCountByLength: [i64; 4],
    deletionCountByLength: [i64; 4],
}
impl IndelSummary {
    pub fn update2(&mut self, eval: &VC, comp: Option<&VC>, singleton: bool) -> HtsResult<()> {
        if eval.isSNP() {
            self.n_SNPs += eval.getAlternateAlleles().len() as i64;
            self.n_singleton_SNPs += i64::from(singleton);
            self.nSNPHets += i64::from(eval.getHetCount().map_err(user)?);
            self.nSNPHoms += i64::from(eval.getHomVarCount().map_err(user)?);
        } else if eval.isIndel() {
            self.nIndelSites += 1;
            self.n_multiallelic_indel_sites += i64::from(!eval.isBiallelic());
            self.nIndelHets += i64::from(eval.getHetCount().map_err(user)?);
            self.nIndelHoms += i64::from(eval.getHomVarCount().map_err(user)?);
            for alt in eval.getAlternateAlleles() {
                self.n_indels += 1;
                self.n_singleton_indels += i64::from(singleton);
                self.n_novel_indels += i64::from(comp.is_none());
                let size = alt.length() - eval.getReference().length();
                if size == 0 {
                    return Err("Allele size not expected to be zero for indel".into());
                }
                let hist = if size > 0 {
                    self.n_insertions += 1;
                    self.n_large_insertions += i64::from(size > 10);
                    &mut self.insertionCountByLength
                } else {
                    self.n_deletions += 1;
                    self.n_large_deletions += i64::from(size < -10);
                    &mut self.deletionCountByLength
                };
                if let Some(bin) = hist.get_mut(size.unsigned_abs() as usize) {
                    *bin += 1;
                }
                if eval
                    .getAttributeAsString("SNPEFF_GENE_BIOTYPE", None)
                    .as_deref()
                    == Some("protein_coding")
                {
                    match eval.getAttributeAsString("SNPEFF_EFFECT", None).as_deref() {
                        None | Some("missing") => {
                            return Err(crate::queryname_sam::exception(
                                "org.broadinstitute.hellbender.exceptions.GATKException",
                                format!(
                                "Saw SNPEFF_GENE_BIOTYPE but unexpected no SNPEFF_EFFECT at {eval}"
                            ),
                            ))
                        }
                        Some("FRAME_SHIFT") => self.n_coding_indels_frameshifting += 1,
                        Some(effect) if effect.starts_with("CODON") => {
                            self.n_coding_indels_in_frame += 1
                        }
                        _ => (),
                    }
                }
            }
        }
        Ok(())
    }
    pub fn insertion_to_deletion_ratio(&self) -> String {
        ratio(self.n_insertions, self.n_deletions)
    }
    pub fn finalizeEvaluation(&self) -> Vec<String> {
        let lengths = |bins: &[i64; 4]| ratio(bins[1] + bins[2], bins[3]);
        vec![
            self.n_SNPs.to_string(),
            self.n_singleton_SNPs.to_string(),
            self.n_indels.to_string(),
            self.n_singleton_indels.to_string(),
            self.n_indels_matching_gold_standard.to_string(),
            percent(self.n_indels_matching_gold_standard, self.n_indels),
            self.n_multiallelic_indel_sites.to_string(),
            percent(self.n_multiallelic_indel_sites, self.nIndelSites),
            ratio(self.n_SNPs, self.n_indels),
            ratio(self.n_singleton_SNPs, self.n_singleton_indels),
            self.n_novel_indels.to_string(),
            percent(self.n_novel_indels, self.n_indels),
            self.n_insertions.to_string(),
            self.n_deletions.to_string(),
            self.insertion_to_deletion_ratio(),
            self.n_large_deletions.to_string(),
            self.n_large_insertions.to_string(),
            ratio(self.n_large_insertions, self.n_large_deletions),
            self.n_coding_indels_frameshifting.to_string(),
            self.n_coding_indels_in_frame.to_string(),
            percent(
                self.n_coding_indels_frameshifting,
                self.n_coding_indels_in_frame + self.n_coding_indels_frameshifting,
            ),
            ratio(self.nSNPHets, self.nSNPHoms),
            ratio(self.nIndelHets, self.nIndelHoms),
            lengths(&self.insertionCountByLength),
            lengths(&self.deletionCountByLength),
        ]
    }
}
