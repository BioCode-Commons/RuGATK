//! VariantRecalibratorArgumentCollection.Mode for the tranche readers and writer.
#![allow(non_snake_case)]

#[allow(clippy::upper_case_acronyms)]
#[derive(Clone, Copy, Debug, PartialEq, Eq)]
pub(crate) enum Mode {
    SNP,
    INDEL,
    BOTH,
}

impl Mode {
    // Both callers need the exact Java enum name. Barclay wraps a failed
    // lookup differently from the file reader.
    pub(crate) fn valueOf(name: &str) -> Option<Self> {
        match name {
            "SNP" => Some(Self::SNP),
            "INDEL" => Some(Self::INDEL),
            "BOTH" => Some(Self::BOTH),
            _ => None,
        }
    }

    pub(crate) fn name(self) -> &'static str {
        match self {
            Self::SNP => "SNP",
            Self::INDEL => "INDEL",
            Self::BOTH => "BOTH",
        }
    }
}
