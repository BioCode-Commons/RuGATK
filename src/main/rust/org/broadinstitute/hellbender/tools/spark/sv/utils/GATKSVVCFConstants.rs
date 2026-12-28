//! Constants shared by the structural variant walker and its parsers.
#![allow(non_snake_case)]
pub(crate) const STRATUM_INFO_KEY: &str = "STRAT";
pub(crate) const SVTYPE: &str = "SVTYPE";
pub(crate) const SVLEN: &str = "SVLEN";
pub(crate) const IMPRECISE: &str = "IMPRECISE";
pub(crate) const HOMOLOGY_LENGTH: &str = "HOMLEN";
pub(crate) const CIPOS: &str = "CIPOS";
pub(crate) const CIEND: &str = "CIEND";
pub(crate) const SYMB_ALT_STRING_DEL: &str = "DEL";
pub(crate) const READ_PAIR_SUPPORT: &str = "READ_PAIR_SUPPORT";
pub(crate) const SPLIT_READ_SUPPORT: &str = "SPLIT_READ_SUPPORT";
pub(crate) const INTERVAL_VARIANT_ID_FIELD_SEPARATOR: &str = "_";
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
pub(crate) const SYMB_ALT_STRING_INV: &str = "INV";
pub(crate) const SYMB_ALT_STRING_INS: &str = "INS";
pub(crate) const SYMB_ALT_STRING_DUP: &str = "DUP";
pub(crate) const SYMB_ALT_STRING_INVDUP: &str = "DUP:INV";
pub(crate) const CPX_SV_SYB_ALT_ALLELE_STR: &str = "CPX";
pub(crate) const SEQ_ALT_HAPLOTYPE: &str = "SEQ_ALT_HAPLOTYPE";
pub(crate) const INSERTED_SEQUENCE: &str = "INSSEQ";
pub(crate) const INSERTED_SEQUENCE_LENGTH: &str = "INSLEN";
pub(crate) const INSERTED_SEQUENCE_MAPPINGS: &str = "INSSEQ_MAP";
pub(crate) const HOMOLOGY: &str = "HOMSEQ";
pub(crate) const EXTERNAL_CNV_CALLS: &str = "EXTERNAL_CNV_CALLS";
pub(crate) const LINK: &str = "LINK";
pub(crate) const CONTIG_NAMES: &str = "CTG_NAMES";
pub(crate) const TOTAL_MAPPINGS: &str = "TOTAL_MAPPINGS";
pub(crate) const MAPPING_QUALITIES: &str = "MAPPING_QUALITIES";
pub(crate) const HQ_MAPPINGS: &str = "HQ_MAPPINGS";
pub(crate) const ALIGN_LENGTHS: &str = "ALIGN_LENGTHS";
pub(crate) const MAX_ALIGN_LENGTH: &str = "MAX_ALIGN_LENGTH";
pub(crate) const CTG_GOOD_NONCANONICAL_MAPPING: &str = "CTG_GOOD_NONCANONICAL_MAPPING";
pub(crate) const BND_MATEID_STR: &str = "MATEID";
pub(crate) const INV33: &str = "INV33";
pub(crate) const INV55: &str = "INV55";
pub(crate) const DUP_REPEAT_UNIT_REF_SPAN: &str = "DUP_REPEAT_UNIT_REF_SPAN";
pub(crate) const DUP_SEQ_CIGARS: &str = "DUP_SEQ_CIGARS";
pub(crate) const DUPLICATION_NUMBERS: &str = "DUP_NUM";
pub(crate) const DUP_ANNOTATIONS_IMPRECISE: &str = "DUP_ANNOTATIONS_IMPRECISE";
pub(crate) const DUP_IMPRECISE_AFFECTED_RANGE: &str = "DUP_IMPRECISE_AFFECTED_RANGE";
pub(crate) const DUP_ORIENTATIONS: &str = "DUP_ORIENTATIONS";
pub(crate) const DUP_TAN_CONTRACTION_STRING: &str = "CONTRACTION";
pub(crate) const DUP_TAN_EXPANSION_STRING: &str = "EXPANSION";
pub(crate) const DUP_TAN_CONTRACTION_INTERNAL_ID_START_STRING: &str = "DEL-DUPLICATION-TANDEM-CONTRACTION";
pub(crate) const DUP_TAN_EXPANSION_INTERNAL_ID_START_STRING: &str = "INS-DUPLICATION-TANDEM-EXPANSION";
pub(crate) const CPX_EVENT_ALT_ARRANGEMENTS: &str = "ALT_ARRANGEMENT";
pub(crate) const CPX_SV_REF_SEGMENTS: &str = "SEGMENTS";
pub(crate) const CPX_EVENT_KEY: &str = "CPX_EVENT";
pub(crate) const COPY_NUMBER_FORMAT: &str = "CN";
pub(crate) const COPY_NUMBER_QUALITY_FORMAT: &str = "CNQ";
pub(crate) const ASSEMBLY_BASED_VARIANT_MQ_FILTER_KEY: &str = "LOW_MQ";
pub(crate) const ASSEMBLY_BASED_VARIANT_ALN_LENGTH_FILTER_KEY: &str = "SHORT_ALN";
pub(crate) const LOW_QS_SCORE_FILTER_KEY: &str = "LOW_QS";
pub(crate) const FREQUENCY_FILTER_KEY: &str = "FREQ";
pub(crate) const BREAKEND_STR: &str = "BND";
