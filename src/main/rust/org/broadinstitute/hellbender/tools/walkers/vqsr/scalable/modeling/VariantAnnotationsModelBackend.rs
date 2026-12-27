#![allow(non_camel_case_types, non_snake_case)]
#[derive(Copy, Clone, Debug, Eq, PartialEq)]
pub enum VariantAnnotationsModelBackend {
    JAVA_BGMM,
    PYTHON_IFOREST,
    PYTHON_SCRIPT,
}
impl VariantAnnotationsModelBackend {
    pub fn values() -> [Self; 3] {
        [Self::JAVA_BGMM, Self::PYTHON_IFOREST, Self::PYTHON_SCRIPT]
    }
}
