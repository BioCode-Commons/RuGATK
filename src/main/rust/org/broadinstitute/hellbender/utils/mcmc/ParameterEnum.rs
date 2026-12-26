//! The enum identity and name operations required by GATK's parameter tables.
#![allow(non_snake_case)]
pub trait ParameterEnum: Copy + Eq + 'static {
    const CLASS_NAME: &'static str;
    fn values() -> &'static [Self];
    fn toString(self) -> &'static str;

    fn valueOf(name: &str) -> Option<Self> {
        Self::values()
            .iter()
            .copied()
            .find(|p| p.toString() == name)
    }
}
