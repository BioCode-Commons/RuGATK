//! A field and its @DataPoint annotation in declaration order.
#[derive(Clone, Copy)]
pub(super) struct DataPoint {
    pub field: &'static str,
    pub format: &'static str,
    // Java exposes descriptions through reflection even for unnamed values.
    #[allow(dead_code)]
    pub description: &'static str,
}
impl DataPoint {
    pub const fn new(field: &'static str, format: &'static str, description: &'static str) -> Self {
        Self {
            field,
            format,
            description,
        }
    }
    pub fn column(&self) -> (&'static str, &'static str) {
        (
            self.field,
            if self.format.is_empty() {
                "%s"
            } else {
                self.format
            },
        )
    }
}
