//! This table is included only when all five contributing evaluations are present.
use super::*;
use crate::annotation_utils_native::formatTwoDecimals as dec;
pub(super) const COLUMNS: &[(&str, &str)] = &[
    ("concordantRate", "%.2f"),
    ("nSNPs", "%d"),
    ("nSNPloci", "%d"),
    ("nIndels", "%d"),
    ("nIndelLoci", "%d"),
    ("indelRatio", "%s"),
    ("indelRatioLociBased", "%.2f"),
    ("tiTvRatio", "%.2f"),
];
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
