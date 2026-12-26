//! This table is included only when all five contributing evaluations are present.
use super::*;
use crate::annotation_utils_native::formatTwoDecimals as dec;
pub(super) const ANALYSIS: super::analysis::Analysis = super::analysis::Analysis {
    name: "",
    description: "Metrics Collection",
    fields: super::analysis::Fields::DataPoints(&[
        super::data_point::DataPoint::new("concordantRate", "%.2f", "The concordance rate from CompOverlap"),
        super::data_point::DataPoint::new("nSNPs", "%d", "Number of SNPs from IndelSummary"),
        super::data_point::DataPoint::new("nSNPloci", "%d", "Number of SNP loci from CountVariants"),
        super::data_point::DataPoint::new("nIndels", "%d", "Number of indels from IndelSummary"),
        super::data_point::DataPoint::new("nIndelLoci", "%d", "Number of indel loci from MultiallelicSummary"),
        super::data_point::DataPoint::new("indelRatio", "", "Insertion  to deletion ratio from IndelSummary"),
        super::data_point::DataPoint::new("indelRatioLociBased", "%.2f", "Insertion to deletion ratio from CountVariants"),
        super::data_point::DataPoint::new("tiTvRatio", "%.2f", "The transition to transversion ratio from TiTvVariantEvaluator"),
    ]),
};
pub(super) fn setData(
    comp: &comp_overlap::CompOverlap,
    indels: &indel::IndelSummary,
    counts: &count::CountVariants,
    multi: &multi::MultiallelicSummary,
    titv: &titv::TiTvVariantEvaluator,
) -> Vec<String> {
    vec![
        dec(comp.concordantRate()),
        indels.n_SNPs.to_string(),
        counts.nSNPs.to_string(),
        indels.n_indels.to_string(),
        multi.nIndels.to_string(),
        indels.insertion_to_deletion_ratio(),
        dec(counts.insertionDeletionRatio()),
        dec(titv.tiTvRatio()),
    ]
}
