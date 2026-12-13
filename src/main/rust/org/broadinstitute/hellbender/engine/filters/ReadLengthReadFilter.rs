//! ReadLengthReadFilter from GATK 4.7.0.0.
pub(crate) struct ReadLengthReadFilter {
    pub minimum: i32,
    pub maximum: i32,
}

impl ReadLengthReadFilter {
    pub fn test(&self, read_length: i32) -> bool {
        read_length >= self.minimum && read_length <= self.maximum
    }
}
