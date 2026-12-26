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

#[cfg(feature = "htsjdk-jni")]
pub use lookup_tables::*;
#[cfg(feature = "htsjdk-jni")]
mod lookup_tables {
use crate::reference_types::{text, Failure, HtsResult};
use jni::JNIEnv;
use std::{collections::HashMap, sync::OnceLock};

// Java builds each enum's lookup table once using the default locale at class
// initialization; later queries use the default locale at the time of the call.
fn toLowerCase(env: &mut JNIEnv, string: &str) -> HtsResult<String> {
    env.with_local_frame(4, |env| {
        let value = env.new_string(string)?;
        text(env, &value, "toLowerCase")
    })
}

macro_rules! field_enum {
    ($enum:ident { $($name:ident => $value:literal),+ $(,)? }) => {
        #[derive(Debug, Clone, Copy, PartialEq, Eq)]
        #[repr(u8)]
        pub enum $enum { $($name),+ }

        impl $enum {
            pub const VALUES: &'static [Self] = &[$(Self::$name),+];

            pub fn name(self) -> &'static str {
                match self { $(Self::$name => stringify!($name)),+ }
            }
            pub fn ordinal(self) -> i32 { self as i32 }

            pub fn toString(self) -> &'static str {
                match self { $(Self::$name => $value),+ }
            }

            pub fn valueOf(env: &mut JNIEnv, name: Option<&str>) -> HtsResult<Self> {
                Self::values(env)?;
                let name = name.ok_or_else(|| Failure(3, "java.lang.NullPointerException: Name is null".into()))?;
                Self::VALUES.iter().copied().find(|value| value.name() == name).ok_or_else(|| {
                    Failure(3, format!(
                        "java.lang.IllegalArgumentException: No enum constant org.broadinstitute.hellbender.utils.codecs.gtf.GencodeGTFFieldConstants.{}.{}",
                        stringify!($enum), name))
                })
            }
        }
    };
}

macro_rules! lookup {
    ($enum:ident $(, $from:literal => $to:literal)?) => {
        impl $enum {
            fn value_map(env: &mut JNIEnv) -> HtsResult<&'static HashMap<String, Self>> {
                static VALUE_MAP: OnceLock<Result<HashMap<String, $enum>, Failure>> = OnceLock::new();
                VALUE_MAP.get_or_init(|| {
                    let mut values = HashMap::with_capacity(Self::VALUES.len());
                    for &value in Self::VALUES {
                        values.insert(toLowerCase(env, value.toString())?, value);
                    }
                    Ok(values)
                }).as_ref().map_err(|e| Failure(e.0, e.1.clone()))
            }

            pub fn values(env: &mut JNIEnv) -> HtsResult<&'static [Self]> {
                Self::value_map(env)?;
                Ok(Self::VALUES)
            }

            pub fn getEnum(env: &mut JNIEnv, value: Option<&str>) -> HtsResult<Self> {
                let table = Self::value_map(env)?;
                let s = value.ok_or_else(|| Failure(3, r#"java.lang.NullPointerException: Cannot invoke "String.toLowerCase()" because "s" is null"#.into()))?;
                let lower = toLowerCase(env, s)?;
                let key = lower.as_str();
                $(let key = if key == $from { $to } else { key };)?
                table.get(key).copied().ok_or_else(|| Failure(3, format!("java.lang.IllegalArgumentException: Unexpected value: {s}")))
            }
        }
    };
}

field_enum! { KnownGeneBiotype {
    IG_C_GENE => "IG_C_gene",
    IG_D_GENE => "IG_D_gene",
    IG_J_GENE => "IG_J_gene",
    IG_LV_GENE => "IG_LV_gene",
    IG_V_GENE => "IG_V_gene",
    TR_C_GENE => "TR_C_gene",
    TR_J_GENE => "TR_J_gene",
    TR_V_GENE => "TR_V_gene",
    TR_D_GENE => "TR_D_gene",
    IG_PSEUDOGENE => "IG_pseudogene",
    IG_C_PSEUDOGENE => "IG_C_pseudogene",
    IG_J_PSEUDOGENE => "IG_J_pseudogene",
    IG_V_PSEUDOGENE => "IG_V_pseudogene",
    TR_V_PSEUDOGENE => "TR_V_pseudogene",
    TR_J_PSEUDOGENE => "TR_J_pseudogene",
    MT_RRNA => "Mt_rRNA",
    MT_TRNA => "Mt_tRNA",
    MIRNA => "miRNA",
    MISC_RNA => "misc_RNA",
    RRNA => "rRNA",
    SCRNA => "scRNA",
    SNRNA => "snRNA",
    SNORNA => "snoRNA",
    RIBOZYME => "ribozyme",
    SRNA => "sRNA",
    SCARNA => "scaRNA",
    TRNA => "tRNA",
    TMRNA => "tmRNA",
    MT_TRNA_PSEUDOGENE => "Mt_tRNA_pseudogene",
    TRNA_PSEUDOGENE => "tRNA_pseudogene",
    SNORNA_PSEUDOGENE => "snoRNA_pseudogene",
    SNRNA_PSEUDOGENE => "snRNA_pseudogene",
    SCRNA_PSEUDOGENE => "scRNA_pseudogene",
    RRNA_PSEUDOGENE => "rRNA_pseudogene",
    MISC_RNA_PSEUDOGENE => "misc_RNA_pseudogene",
    MIRNA_PSEUDOGENE => "miRNA_pseudogene",
    TEC => "TEC",
    NONSENSE_MEDIATED_DECAY => "nonsense_mediated_decay",
    NON_STOP_DECAY => "non_stop_decay",
    RETAINED_INTRON => "retained_intron",
    PROTEIN_CODING => "protein_coding",
    PROTEIN_CODING_LOF => "protein_coding_LoF",
    PROTEIN_CODING_CDS_NOT_DEFINED => "protein_coding_CDS_not_defined",
    PROCESSED_TRANSCRIPT => "processed_transcript",
    NON_CODING => "non_coding",
    AMBIGUOUS_ORF => "ambiguous_orf",
    SENSE_INTRONIC => "sense_intronic",
    SENSE_OVERLAPPING => "sense_overlapping",
    ANTISENSE => "antisense",
    ANTISENSE_RNA => "antisense_RNA",
    KNOWN_NCRNA => "known_ncrna",
    PSEUDOGENE => "pseudogene",
    PROCESSED_PSEUDOGENE => "processed_pseudogene",
    POLYMORPHIC_PSEUDOGENE => "polymorphic_pseudogene",
    RETROTRANSPOSED => "retrotransposed",
    TRANSCRIBED_PROCESSED_PSEUDOGENE => "transcribed_processed_pseudogene",
    TRANSCRIBED_UNPROCESSED_PSEUDOGENE => "transcribed_unprocessed_pseudogene",
    TRANSCRIBED_UNITARY_PSEUDOGENE => "transcribed_unitary_pseudogene",
    TRANSLATED_PROCESSED_PSEUDOGENE => "translated_processed_pseudogene",
    TRANSLATED_UNPROCESSED_PSEUDOGENE => "translated_unprocessed_pseudogene",
    UNITARY_PSEUDOGENE => "unitary_pseudogene",
    UNPROCESSED_PSEUDOGENE => "unprocessed_pseudogene",
    ARTIFACT => "artifact",
    LINCRNA => "lincRNA",
    LNCRNA => "lncRNA",
    MACRO_LNCRNA => "macro_lncRNA",
    THREE_PRIME_OVERLAPPING_NCRNA => "3prime_overlapping_ncRNA",
    DISRUPTED_DOMAIN => "disrupted_domain",
    VAULTRNA => "vaultRNA",
    BIDIRECTIONAL_PROMOTER_LNCRNA => "bidirectional_promoter_lncRNA",
} }
lookup!(KnownGeneBiotype, "ncrna" => "non_coding");

field_enum! { GeneTranscriptStatus {
    KNOWN => "KNOWN",
    NOVEL => "NOVEL",
    PUTATIVE => "PUTATIVE",
} }

impl GeneTranscriptStatus {
    pub fn values(_env: &mut JNIEnv) -> HtsResult<&'static [Self]> {
        Ok(Self::VALUES)
    }
}

field_enum! { LocusLevel {
    VERIFIED => "1",
    MANUALLY_ANNOTATED => "2",
    AUTOMATICALLY_ANNOTATED => "3",
} }
lookup!(LocusLevel);

field_enum! { FeatureTag {
    THREE_PRIME_NESTED_SUPPORTED_EXTENSION => "3_nested_supported_extension",
    THREE_PRIME_STANDARD_SUPPORTED_EXTENSION => "3_standard_supported_extension",
    FOURFIVEFOUR_RNA_SEQ_SUPPORTED => "454_RNA_Seq_supported",
    FIVE_PRIME_NESTED_SUPPORTED_EXTENSION => "5_nested_supported_extension",
    FIVE_PRIME_STANDARD_SUPPORTED_EXTENSION => "5_standard_supported_extension",
    ALTERNATIVE_3_UTR => "alternative_3_UTR",
    ALTERNATIVE_5_UTR => "alternative_5_UTR",
    APPRIS_PRINCIPAL => "appris_principal",
    APPRIS_PRINCIPAL_1 => "appris_principal_1",
    APPRIS_PRINCIPAL_2 => "appris_principal_2",
    APPRIS_PRINCIPAL_3 => "appris_principal_3",
    APPRIS_PRINCIPAL_4 => "appris_principal_4",
    APPRIS_PRINCIPAL_5 => "appris_principal_5",
    APPRIS_ALTERNATIVE_1 => "appris_alternative_1",
    APPRIS_ALTERNATIVE_2 => "appris_alternative_2",
    APPRIS_CANDIDATE_HIGHEST_SCORE => "appris_candidate_highest_score",
    APPRIS_CANDIDATE_LONGEST_CCDS => "appris_candidate_longest_ccds",
    APPRIS_CANDIDATE_CCDS => "appris_candidate_ccds",
    APPRIS_CANDIDATE_LONGEST_SEQ => "appris_candidate_longest_seq",
    APPRIS_CANDIDATE_LONGEST => "appris_candidate_longest",
    APPRIS_CANDIDATE => "appris_candidate",
    BASIC => "basic",
    BICISTRONIC => "bicistronic",
    CAGE_SUPPORTED_TSS => "CAGE_supported_TSS",
    CCDS => "CCDS",
    CDS_END_NF => "cds_end_NF",
    CDS_START_NF => "cds_start_NF",
    DOTTER_CONFIRMED => "dotter_confirmed",
    DOWNSTREAM_ATG => "downstream_ATG",
    EXP_CONF => "exp_conf",
    FRAGMENTED_LOCUS => "fragmented_locus",
    INFERRED_EXON_COMBINATION => "inferred_exon_combination",
    INFERRED_TRANSCRIPT_MODEL => "inferred_transcript_model",
    LOW_SEQUENCE_QUALITY => "low_sequence_quality",
    MRNA_END_NF => "mRNA_end_NF",
    MRNA_START_NF => "mRNA_start_NF",
    MANE_PLUS_CLINICAL => "MANE_Plus_Clinical",
    MANE_SELECT => "MANE_Select",
    NAGNAG_SPLICE_SITE => "NAGNAG_splice_site",
    NCRNA_HOST => "ncRNA_host",
    NESTED_454_RNA_SEQ_SUPPORTED => "nested_454_RNA_Seq_supported",
    NMD_EXCEPTION => "NMD_exception",
    NMD_LIKELY_IF_EXTENDED => "NMD_likely_if_extended",
    NON_ATG_START => "non_ATG_start",
    NON_CANONICAL_CONSERVED => "non_canonical_conserved",
    NON_CANONICAL_GENOME_SEQUENCE_ERROR => "non_canonical_genome_sequence_error",
    NON_CANONICAL_OTHER => "non_canonical_other",
    NON_CANONICAL_POLYMORPHISM => "non_canonical_polymorphism",
    NON_CANONICAL_TEC => "non_canonical_TEC",
    NON_CANONICAL_U12 => "non_canonical_U12",
    NON_SUBMITTED_EVIDENCE => "non_submitted_evidence",
    NOT_BEST_IN_GENOME_EVIDENCE => "not_best_in_genome_evidence",
    NOT_ORGANISM_SUPPORTED => "not_organism_supported",
    ORPHAN => "orphan",
    OVERLAPPING_LOCUS => "overlapping_locus",
    OVERLAPPING_UORF => "overlapping_uORF",
    PAR => "PAR",
    PSEUDO_CONSENS => "pseudo_consens",
    READTHROUGH_TRANSCRIPT => "readthrough_transcript",
    REFERENCE_GENOME_ERROR => "reference_genome_error",
    RETAINED_INTRON_CDS => "retained_intron_CDS",
    RETAINED_INTRON_FINAL => "retained_intron_final",
    RETAINED_INTRON_FIRST => "retained_intron_first",
    RETROGENE => "retrogene",
    RNA_SEQ_SUPPORTED_ONLY => "RNA_Seq_supported_only",
    RNA_SEQ_SUPPORTED_PARTIAL => "RNA_Seq_supported_partial",
    RP_SUPPORTED_TIS => "RP_supported_TIS",
    SELENO => "seleno",
    SEMI_PROCESSED => "semi_processed",
    SEQUENCE_ERROR => "sequence_error",
    STOP_CODON_READTHROUGH => "stop_codon_readthrough",
    TAGENE => "TAGENE",
    UPSTREAM_ATG => "upstream_ATG",
    UPSTREAM_UORF => "upstream_uORF",
    ENSEMBL_CANNONICAL => "Ensembl_canonical",
    READTHROUGH_GENE => "readthrough_gene",
    ARTIFACTUAL_DUPLICATION => "artifactual_duplication",
} }
lookup!(FeatureTag);

field_enum! { TranscriptSupportLevel {
    ALL_MRNA_VERIFIED => "1",
    BEST_MRNA_SUSPECT => "2",
    SINGLE_EST_SUPPORT => "3",
    BEST_EST_SUSPECT => "4",
    NO_SINGLE_TRANSCRIPT_SUPPORT => "5",
    NA => "NA",
} }
lookup!(TranscriptSupportLevel);

field_enum! { RemapStatus {
    FULL_CONTIG => "full_contig",
    FULL_FRAGMENT => "full_fragment",
    PARTIAL => "partial",
    DELETED => "deleted",
    NO_SEQ_MAP => "no_seq_map",
    GENE_CONFLICT => "gene_conflict",
    GENE_SIZE_CHANGE => "gene_size_change",
    AUTOMATIC_SMALL_NCRNA_GENE => "automatic_small_ncrna_gene",
    AUTOMATIC_GENE => "automatic_gene",
    PSEUDOGENE => "pseudogene",
} }
lookup!(RemapStatus);

field_enum! { RemapTargetStatus {
    NEW => "new",
    LOST => "lost",
    OVERLAP => "overlap",
    NONOVERLAP => "nonOverlap",
} }
lookup!(RemapTargetStatus);
}
