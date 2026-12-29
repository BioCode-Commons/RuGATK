//! FragmentLengthReadFilter from GATK 4.7.0.0.
pub(crate) struct FragmentLengthReadFilter {
    pub minimum: i32,
    pub maximum: i32,
}

impl FragmentLengthReadFilter {
    pub fn test(&self, is_paired: bool, template_length: i32) -> bool {
        // Java Math.abs(Integer.MIN_VALUE) returns Integer.MIN_VALUE.
        let length = template_length.wrapping_abs();
        !is_paired || (length <= self.maximum && length >= self.minimum)
    }
}
