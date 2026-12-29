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
