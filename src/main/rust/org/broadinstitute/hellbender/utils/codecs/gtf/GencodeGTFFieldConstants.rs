//! GENCODE field names and enumerated values from GATK 4.7.0.0.
#![allow(non_snake_case, non_camel_case_types)]

pub const GENE_ID: &str = "gene_id";
pub const TRANSCRIPT_ID: &str = "transcript_id";
pub const GENE_TYPE: &str = "gene_type";
pub const GENE_BIOTYPE: &str = "gene_biotype";
pub const GENE_STATUS: &str = "gene_status";
pub const GENE_NAME: &str = "gene_name";
pub const TRANSCRIPT_TYPE: &str = "transcript_type";
pub const TRANSCRIPT_BIOTYPE: &str = "transcript_biotype";
pub const TRANSCRIPT_STATUS: &str = "transcript_status";
pub const TRANSCRIPT_NAME: &str = "transcript_name";
pub const LEVEL: &str = "level";
pub const EXON_NUMBER: &str = "exon_number";
pub const EXON_ID: &str = "exon_id";

pub mod GencodeOptionalFields {
    pub const TAG: &str = "tag";
    pub const CCDSID: &str = "ccdsid";
    pub const HAVANA_GENE: &str = "havana_gene";
    pub const HAVANA_TRANSCRIPT: &str = "havana_transcript";
    pub const PROTEIN_ID: &str = "protein_id";
    pub const ONT: &str = "ont";
    pub const TRANSCRIPT_SUPPORT_LEVEL: &str = "transcript_support_level";
    pub const REMAP_STATUS: &str = "remap_status";
    pub const REMAP_ORIGINAL_ID: &str = "remap_original_id";
    pub const REMAP_ORIGINAL_LOCATION: &str = "remap_original_location";
    pub const REMAP_NUM_MAPPINGS: &str = "remap_num_mappings";
    pub const REMAP_TARGET_STATUS: &str = "remap_target_status";
    pub const REMAP_SUBSTITUTED_MISSING_TARGET: &str = "remap_substituted_missing_target";
    pub const HGNC_ID: &str = "hgnc_id";
    pub const MGI_ID: &str = "mgi_id";
}
