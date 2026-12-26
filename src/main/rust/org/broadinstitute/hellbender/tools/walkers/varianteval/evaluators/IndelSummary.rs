use super::{
    evaluator::{formattedPercent as percent, formattedRatio as ratio},
    *,
};
pub(super) const COLUMNS: &[(&str, &str)] = &[
    ("n_SNPs", "%d"),
    ("n_singleton_SNPs", "%d"),
    ("n_indels", "%d"),
    ("n_singleton_indels", "%d"),
    ("n_indels_matching_gold_standard", "%d"),
    ("gold_standard_matching_rate", "%s"),
    ("n_multiallelic_indel_sites", "%s"),
    ("percent_of_sites_with_more_than_2_alleles", "%s"),
    ("SNP_to_indel_ratio", "%s"),
    ("SNP_to_indel_ratio_for_singletons", "%s"),
    ("n_novel_indels", "%d"),
    ("indel_novelty_rate", "%s"),
    ("n_insertions", "%s"),
    ("n_deletions", "%s"),
    ("insertion_to_deletion_ratio", "%s"),
    ("n_large_deletions", "%s"),
    ("n_large_insertions", "%s"),
    ("insertion_to_deletion_ratio_for_large_indels", "%s"),
    ("n_coding_indels_frameshifting", "%s"),
    ("n_coding_indels_in_frame", "%s"),
    ("frameshift_rate_for_coding_indels", "%s"),
    ("SNP_het_to_hom_ratio", "%s"),
    ("indel_het_to_hom_ratio", "%s"),
    ("ratio_of_1_and_2_to_3_bp_insertions", "%s"),
    ("ratio_of_1_and_2_to_3_bp_deletions", "%s"),
];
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
