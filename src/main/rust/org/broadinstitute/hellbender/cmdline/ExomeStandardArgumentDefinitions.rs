//! Command line spellings from GATK's ExomeStandardArgumentDefinitions.
//! Aliases belong to individual tools. TARGET and TUMOR_BAM both use "T".

pub const SEGMENT_FILE_LONG_NAME: &str = "segments";
pub const SEGMENT_FILE_SHORT_NAME: &str = "S";
pub const TARGET_FILE_LONG_NAME: &str = "targets";
pub const TARGET_FILE_SHORT_NAME: &str = "T";
pub const BAITS_FILE_LONG_NAME: &str = "baits";
pub const BAITS_FILE_SHORT_NAME: &str = "B";
pub const LEGACY_SEG_FILE_LONG_NAME: &str = "legacy";
pub const LEGACY_SEG_FILE_SHORT_NAME: &str = "LEG";
pub const NORMAL_BAM_FILE_LONG_NAME: &str = "normal";
pub const NORMAL_BAM_FILE_SHORT_NAME: &str = "N";
pub const TUMOR_BAM_FILE_LONG_NAME: &str = "tumor";
pub const TUMOR_BAM_FILE_SHORT_NAME: &str = "T";
pub const SNP_FILE_LONG_NAME: &str = "snpIntervals";
pub const SNP_FILE_SHORT_NAME: &str = "SNP";
pub const SITES_FILE_LONG_NAME: &str = "siteIntervals";
pub const SITES_FILE_SHORT_NAME: &str = "SITES";
pub const ALLELIC_COUNTS_FILE_LONG_NAME: &str = "hets";
pub const ALLELIC_COUNTS_FILE_SHORT_NAME: &str = "HET";
pub const NORMAL_ALLELIC_COUNTS_FILE_LONG_NAME: &str = "normalHets";
pub const NORMAL_ALLELIC_COUNTS_FILE_SHORT_NAME: &str = "NHET";
pub const TUMOR_ALLELIC_COUNTS_FILE_LONG_NAME: &str = "tumorHets";
pub const TUMOR_ALLELIC_COUNTS_FILE_SHORT_NAME: &str = "THET";
pub const PON_FILE_LONG_NAME: &str = "panelOfNormals";
pub const PON_FILE_SHORT_NAME: &str = "PON";
pub const ALLELIC_PON_FILE_LONG_NAME: &str = "allelicPanelOfNormals";
pub const ALLELIC_PON_FILE_SHORT_NAME: &str = "aPON";
pub const AF_PARAMETER_FILE_LONG_NAME: &str = "paramAF";
pub const AF_PARAMETER_FILE_SHORT_NAME: &str = "AF";
pub const LOG2_LONG_NAME: &str = "log2Input";
pub const LOG2_SHORT_NAME: &str = "LOG";
pub const PRE_TANGENT_NORMALIZED_COUNTS_FILE_LONG_NAME: &str = "preTangentNormalized";
pub const PRE_TANGENT_NORMALIZED_COUNTS_FILE_SHORT_NAME: &str = "PTN";
pub const TANGENT_NORMALIZED_COUNTS_FILE_LONG_NAME: &str = "tangentNormalized";
pub const TANGENT_NORMALIZED_COUNTS_FILE_SHORT_NAME: &str = "TN";
