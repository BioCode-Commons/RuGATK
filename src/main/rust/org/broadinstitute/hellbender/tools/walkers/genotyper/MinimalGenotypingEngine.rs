//! Allele retention and call source for the minimal engine used by GenotypeGVCFs.
#![allow(non_snake_case)]
use crate::genotyping_engine::GenotypingPolicy;
use jni::objects::JObject;

pub struct MinimalGenotypingEngine {
    pub annotateAllSitesWithPLs: bool,
}
impl GenotypingPolicy for MinimalGenotypingEngine {
    fn annotateAllSitesWithPLs(&self) -> bool {
        self.annotateAllSitesWithPLs
    }
    fn forceKeepAllele(&self, _allele: &JObject) -> bool {
        self.annotateAllSitesWithPLs
    }
    fn callSourceString(&self) -> &'static str {
        "UG_call"
    }
}
