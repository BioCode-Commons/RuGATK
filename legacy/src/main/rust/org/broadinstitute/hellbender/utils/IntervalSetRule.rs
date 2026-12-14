//! Set operators for combining lists of intervals.
#[allow(clippy::upper_case_acronyms)]
#[derive(Clone, Copy, Default, Eq, PartialEq)]
pub(crate) enum IntervalSetRule {
    #[default]
    UNION,
    INTERSECTION,
}
impl std::str::FromStr for IntervalSetRule {
    type Err = ();
    fn from_str(value: &str) -> Result<Self, Self::Err> {
        match value {
            "UNION" => Ok(Self::UNION),
            "INTERSECTION" => Ok(Self::INTERSECTION),
            _ => Err(()),
        }
    }
}
