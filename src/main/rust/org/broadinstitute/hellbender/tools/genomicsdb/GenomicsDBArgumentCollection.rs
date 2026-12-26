//! GATK 4.7.0.0 GenomicsDB argument values, independent of the input codec.
#![allow(non_snake_case)]
#[derive(Clone, Copy)]
pub struct GenomicsDBArgumentCollection {
    pub maxDiploidAltAllelesThatCanBeGenotyped: i32,
    pub callGenotypes: bool,
    pub useBCFCodec: bool,
    pub sharedPosixFSOptimizations: bool,
    pub useGcsHdfsConnector: bool,
}
impl Default for GenomicsDBArgumentCollection {
    fn default() -> Self {
        Self {
            // HTSJDK GenotypeLikelihoods.MAX_DIPLOID_ALT_ALLELES_THAT_CAN_BE_GENOTYPED
            maxDiploidAltAllelesThatCanBeGenotyped: 50,
            callGenotypes: false,
            useBCFCodec: false,
            sharedPosixFSOptimizations: false,
            useGcsHdfsConnector: false,
        }
    }
}

#[cfg(feature = "htsjdk-jni")]
pub(crate) use cli::FIELDS;

#[cfg(feature = "htsjdk-jni")]
mod cli {
    use super::GenomicsDBArgumentCollection;
    use crate::reference_types::HtsResult;
    use crate::variant_walker_base::writer_arguments::{field, HeaderArgument, Parsed};
    use jni::JNIEnv;

    const MAX_ALTS: &str = "genomicsdb-max-alternate-alleles";
    const CALL: &str = "call-genotypes";
    const BCF: &str = "genomicsdb-use-bcf-codec";
    const SHARED: &str = "genomicsdb-shared-posixfs-optimizations";
    const GCS: &str = "genomicsdb-use-gcs-hdfs-connector";
    pub(crate) const FIELDS: [HeaderArgument; 5] = [
        field(MAX_ALTS, "", "Integer", false, Some("50"), None),
        field(CALL, "", "Boolean", false, Some("false"), None),
        field(BCF, "", "Boolean", false, Some("false"), None),
        field(SHARED, "", "Boolean", false, Some("false"), None),
        field(GCS, "", "Boolean", false, Some("false"), None),
    ];
    impl GenomicsDBArgumentCollection {
        pub(crate) fn parseArguments(env: &mut JNIEnv, parsed: &Parsed) -> HtsResult<Self> {
            let defaults = Self::default();
            Ok(Self {
                maxDiploidAltAllelesThatCanBeGenotyped: parsed
                    .integer(env, MAX_ALTS)?
                    .unwrap_or(defaults.maxDiploidAltAllelesThatCanBeGenotyped),
                callGenotypes: parsed.boolean(CALL, false),
                useBCFCodec: parsed.boolean(BCF, false),
                sharedPosixFSOptimizations: parsed.boolean(SHARED, false),
                useGcsHdfsConnector: parsed.boolean(GCS, false),
            })
        }
    }
}
