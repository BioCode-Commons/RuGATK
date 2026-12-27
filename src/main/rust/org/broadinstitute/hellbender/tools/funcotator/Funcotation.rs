//! Read-only field access used by custom MAF annotations. A missing column
//! is distinct from a column whose serialized value is the empty string.
pub(in crate::funcotate_segments) trait Funcotation {
    fn getDataSourceName(&self) -> &str;
    fn getField(&self, fieldName: &str) -> Option<&str>;
    fn getFieldOrDefault<'a>(&'a self, fieldName: &str, defaultValue: &'a str) -> &'a str {
        self.getField(fieldName).unwrap_or(defaultValue)
    }
}
