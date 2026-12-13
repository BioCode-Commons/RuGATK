//! MappingQualityReadFilter from GATK 4.7.0.0.
pub(crate) struct MappingQualityReadFilter {
    pub minimum: i32,
    pub maximum: Option<i32>,
}

impl MappingQualityReadFilter {
    pub fn test(&self, mapping_quality: u8) -> bool {
        let quality = i32::from(mapping_quality);
        quality >= self.minimum && self.maximum.is_none_or(|maximum| quality <= maximum)
    }
}
