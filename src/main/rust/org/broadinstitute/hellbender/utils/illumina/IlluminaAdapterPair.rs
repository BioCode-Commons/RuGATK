//! Adapter names, sequences and declaration order from GATK 4.7.0.0.
#![allow(non_snake_case, non_camel_case_types)]
use crate::adapter_pair::AdapterPair;

#[derive(Debug, Clone, Copy, Eq, PartialEq, Hash)]
pub enum IlluminaAdapterPair {
    PAIRED_END,
    INDEXED,
    SINGLE_END,
    NEXTERA_V1,
    NEXTERA_V2,
    DUAL_INDEXED,
    FLUIDIGM,
    TRUSEQ_SMALLRNA,
    ALTERNATIVE_SINGLE_END,
}

impl IlluminaAdapterPair {
    // ALTERNATIVE_SINGLE_END must follow the longer adapters it overlaps.
    pub const fn values() -> &'static [Self] {
        &[
            Self::PAIRED_END,
            Self::INDEXED,
            Self::SINGLE_END,
            Self::NEXTERA_V1,
            Self::NEXTERA_V2,
            Self::DUAL_INDEXED,
            Self::FLUIDIGM,
            Self::TRUSEQ_SMALLRNA,
            Self::ALTERNATIVE_SINGLE_END,
        ]
    }
    fn sequences(&self) -> (&'static str, &'static str) {
        match self {
            Self::PAIRED_END => (
                "AATGATACGGCGACCACCGAGATCTACACTCTTTCCCTACACGACGCTCTTCCGATCT",
                "AGATCGGAAGAGCGGTTCAGCAGGAATGCCGAGACCGATCTCGTATGCCGTCTTCTGCTTG",
            ),
            Self::INDEXED => (
                "AATGATACGGCGACCACCGAGATCTACACTCTTTCCCTACACGACGCTCTTCCGATCT",
                "AGATCGGAAGAGCACACGTCTGAACTCCAGTCACNNNNNNNNATCTCGTATGCCGTCTTCTGCTTG",
            ),
            Self::SINGLE_END => (
                "AATGATACGGCGACCACCGAGATCTACACTCTTTCCCTACACGACGCTCTTCCGATCT",
                "AGATCGGAAGAGCTCGTATGCCGTCTTCTGCTTG",
            ),
            Self::NEXTERA_V1 => (
                "AATGATACGGCGACCACCGAGATCTACACGCCTCCCTCGCGCCATCAGAGATGTGTATAAGAGACAG",
                "CTGTCTCTTATACACATCTCTGAGCGGGCTGGCAAGGCAGACCGNNNNNNNNATCTCGTATGCCGTCTTCTGCTTG",
            ),
            Self::NEXTERA_V2 => (
                "AATGATACGGCGACCACCGAGATCTACACNNNNNNNNTCGTCGGCAGCGTCAGATGTGTATAAGAGACAG",
                "CTGTCTCTTATACACATCTCCGAGCCCACGAGACNNNNNNNNATCTCGTATGCCGTCTTCTGCTTG",
            ),
            Self::DUAL_INDEXED => (
                "AATGATACGGCGACCACCGAGATCTNNNNNNNNACACTCTTTCCCTACACGACGCTCTTCCGATCT",
                "AGATCGGAAGAGCACACGTCTGAACTCCAGTCACNNNNNNNNATCTCGTATGCCGTCTTCTGCTTG",
            ),
            Self::FLUIDIGM => (
                "AATGATACGGCGACCACCGAGATCTACACTGACGACATGGTTCTACA",
                "AGACCAAGTCTCTGCTACCGTANNNNNNNNNNATCTCGTATGCCGTCTTCTGCTTG",
            ),
            Self::TRUSEQ_SMALLRNA => (
                "AATGATACGGCGACCACCGAGATCTACACGTTCAGAGTTCTACAGTCCGACGATC",
                "TGGAATTCTCGGGTGCCAAGGAACTCCAGTCACNNNNNNATCTCGTATGCCGTCTTCTGCTTG",
            ),
            Self::ALTERNATIVE_SINGLE_END => (
                "AATGATACGGCGACCACCGACAGGTTCAGAGTTCTACAGTCCGACGATC",
                "TCGTATGCCGTCTTCTGCTTG",
            ),
        }
    }
}
impl AdapterPair for IlluminaAdapterPair {
    fn get3PrimeAdapter(&self) -> &str {
        self.sequences().1
    }
    fn get5PrimeAdapter(&self) -> &str {
        self.sequences().0
    }
    fn getName(&self) -> &str {
        match self {
            Self::PAIRED_END => "PAIRED_END",
            Self::INDEXED => "INDEXED",
            Self::SINGLE_END => "SINGLE_END",
            Self::NEXTERA_V1 => "NEXTERA_V1",
            Self::NEXTERA_V2 => "NEXTERA_V2",
            Self::DUAL_INDEXED => "DUAL_INDEXED",
            Self::FLUIDIGM => "FLUIDIGM",
            Self::TRUSEQ_SMALLRNA => "TRUSEQ_SMALLRNA",
            Self::ALTERNATIVE_SINGLE_END => "ALTERNATIVE_SINGLE_END",
        }
    }
}
