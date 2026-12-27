//! GATK 4.7.0.0 BwaArgumentCollection.
#![allow(non_snake_case)]
#[derive(Default)]
pub struct BwaArgumentCollection {
    pub indexImageFile: Option<String>,
    pub singleEndAlignment: bool,
}
impl BwaArgumentCollection {
    pub const SINGLE_END_ALIGNMENT_FULL_NAME: &'static str = "single-end-alignment";
    pub const SINGLE_END_ALIGNMENT_SHORT_NAME: &'static str = "se";
    pub const BWA_MEM_INDEX_IMAGE_FULL_NAME: &'static str = "bwa-mem-index-image";
    pub const BWA_MEM_INDEX_IMAGE_SHORT_NAME: &'static str = "image";
    /// Logical image name before any Spark distribution or local resolution.
    pub fn imageForReference(&self, referenceFile: &str) -> String {
        self.indexImageFile
            .clone()
            .unwrap_or_else(|| format!("{referenceFile}.img"))
    }
}
