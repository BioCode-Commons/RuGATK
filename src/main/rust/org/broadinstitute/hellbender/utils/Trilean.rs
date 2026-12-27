//! Three possible outcomes when comparing a read to an allele.
#[derive(Debug, Copy, Clone, PartialEq, Eq)]
pub enum Trilean {
    TRUE,
    FALSE,
    UNKNOWN,
}

impl Trilean {
    pub const fn of(boolean_value: bool) -> Self {
        if boolean_value { Self::TRUE } else { Self::FALSE }
    }
}
