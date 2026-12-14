//! Choose whether adjacent intervals are merged.
#[allow(non_camel_case_types, clippy::upper_case_acronyms)]
#[derive(Clone, Copy, Default, Eq, PartialEq)]
pub(crate) enum IntervalMergingRule {
    #[default]
    ALL,
    OVERLAPPING_ONLY,
}
impl std::str::FromStr for IntervalMergingRule {
    type Err = ();
    fn from_str(value: &str) -> Result<Self, Self::Err> {
        match value {
            "ALL" => Ok(Self::ALL),
            "OVERLAPPING_ONLY" => Ok(Self::OVERLAPPING_ONLY),
            _ => Err(()),
        }
    }
}
