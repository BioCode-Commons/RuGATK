//! Constants shared by the structural variant walker and its parsers.
#![allow(non_snake_case)]
pub(crate) const STRATUM_INFO_KEY: &str = "STRAT";
pub(crate) const ALGORITHMS_ATTRIBUTE: &str = "ALGORITHMS";
pub(crate) const COMPLEX_VARIANT_SUBTYPES: &[&str] = &[
    "delINV",
    "INVdel",
    "dupINV",
    "INVdup",
    "delINVdel",
    "dupINVdup",
    "delINVdup",
    "dupINVdel",
    "piDUP_FR",
    "piDUP_RF",
    "dDUP",
    "dDUP_iDEL",
    "INS_iDEL",
    "CTX_PP/QQ",
    "CTX_PQ/QP",
    "CTX_INV",
];
#[derive(Debug, Clone, Copy, PartialEq, Eq)]
pub(crate) enum StructuralVariantAnnotationType {
    DEL,
    DUP,
    INS,
    INV,
    CPX,
    BND,
    CTX,
    CNV,
}
impl StructuralVariantAnnotationType {
    pub(crate) fn valueOf(value: &str) -> Option<Self> {
        Some(match value {
            "DEL" => Self::DEL,
            "DUP" => Self::DUP,
            "INS" => Self::INS,
            "INV" => Self::INV,
            "CPX" => Self::CPX,
            "BND" => Self::BND,
            "CTX" => Self::CTX,
            "CNV" => Self::CNV,
            _ => return None,
        })
    }
}

pub(crate) const LOF: &str = "PREDICTED_LOF";
pub(crate) const INT_EXON_DUP: &str = "PREDICTED_INTRAGENIC_EXON_DUP";
pub(crate) const COPY_GAIN: &str = "PREDICTED_COPY_GAIN";
pub(crate) const DUP_PARTIAL: &str = "PREDICTED_DUP_PARTIAL";
pub(crate) const PARTIAL_EXON_DUP: &str = "PREDICTED_PARTIAL_EXON_DUP";
pub(crate) const INTRONIC: &str = "PREDICTED_INTRONIC";
pub(crate) const INV_SPAN: &str = "PREDICTED_INV_SPAN";
pub(crate) const UTR: &str = "PREDICTED_UTR";
pub(crate) const MSV_EXON_OVERLAP: &str = "PREDICTED_MSV_EXON_OVERLAP";
pub(crate) const PROMOTER: &str = "PREDICTED_PROMOTER";
pub(crate) const BREAKEND_EXON: &str = "PREDICTED_BREAKEND_EXONIC";
pub(crate) const INTERGENIC: &str = "PREDICTED_INTERGENIC";
pub(crate) const NONCODING_SPAN: &str = "PREDICTED_NONCODING_SPAN";
pub(crate) const NONCODING_BREAKPOINT: &str = "PREDICTED_NONCODING_BREAKPOINT";
pub(crate) const NEAREST_TSS: &str = "PREDICTED_NEAREST_TSS";
pub(crate) const TSS_DUP: &str = "PREDICTED_TSS_DUP";
pub(crate) const PARTIAL_DISPERSED_DUP: &str = "PREDICTED_PARTIAL_DISPERSED_DUP";
