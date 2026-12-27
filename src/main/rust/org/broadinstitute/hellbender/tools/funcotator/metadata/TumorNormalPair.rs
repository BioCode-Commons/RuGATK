//! Names from the driving VCF, without synthesizing absent samples.
#[derive(Debug, Clone, PartialEq, Eq)]
pub(super) struct TumorNormalPair {
    tumor: String,
    normal: String,
}

impl TumorNormalPair {
    pub(super) fn new(tumor: &str, normal: &str) -> Self {
        Self {
            tumor: tumor.to_owned(),
            normal: normal.to_owned(),
        }
    }
    pub(super) fn getTumor(&self) -> &str {
        &self.tumor
    }
    pub(super) fn getNormal(&self) -> &str {
        &self.normal
    }
}

impl std::fmt::Display for TumorNormalPair {
    fn fmt(&self, f: &mut std::fmt::Formatter<'_>) -> std::fmt::Result {
        write!(
            f,
            "Tumor: {}, Normal: {}",
            self.getTumor(),
            self.getNormal()
        )
    }
}
