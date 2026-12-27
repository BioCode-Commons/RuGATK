//! Strand encoding used in structural-variant supplementary alignments.
#![allow(non_snake_case)]
use crate::failure::{Failure, HtsResult};
use std::fmt;

#[derive(Clone, Copy, Debug, PartialEq, Eq)]
pub enum Strand {
    POSITIVE,
    NEGATIVE,
}

impl Strand {
    pub fn decode(encoding: &str) -> HtsResult<Self> {
        match encoding {
            "+" => Ok(Self::POSITIVE),
            "-" => Ok(Self::NEGATIVE),
            _ => Err(Failure(3, format!(
                "java.util.NoSuchElementException: there is no strand designation for encoding {encoding} valid encodings are: +, -."
            ))),
        }
    }

    pub const fn encodeAsString(self) -> &'static str {
        match self {
            Self::POSITIVE => "+",
            Self::NEGATIVE => "-",
        }
    }
}

impl fmt::Display for Strand {
    fn fmt(&self, f: &mut fmt::Formatter<'_>) -> fmt::Result {
        f.write_str(self.encodeAsString())
    }
}
