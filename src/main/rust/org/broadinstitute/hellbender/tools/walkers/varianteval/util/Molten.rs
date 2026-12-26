//! A @Molten field contributes a row for each map entry.
#[derive(Clone, Copy)]
pub(super) struct Molten {
    pub field: &'static str,
    #[allow(dead_code)]
    pub description: &'static str,
    pub variableName: &'static str,
    pub variableFormat: &'static str,
    pub valueName: &'static str,
    pub valueFormat: &'static str,
}
impl Molten {
    pub fn columns(&self) -> [(&'static str, &'static str); 2] {
        [
            (self.variableName, self.variableFormat),
            (self.valueName, self.valueFormat),
        ]
    }
}
