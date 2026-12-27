//! VQSR command-line tensor metadata, GATK 4.7.0.0.
#![allow(non_snake_case, non_camel_case_types)]
#[derive(Clone, Copy, Debug, Eq, PartialEq)]
pub enum TensorType {
    reference,
    read_tensor,
}

impl TensorType {
    pub fn getHelpDoc(self) -> &'static str {
        match self {
            Self::reference => " 1 Hot encoding of a reference sequence. ",
            Self::read_tensor => concat!(
                "Read tensor are 3D tensors spanning aligned reads, sites and channels. ",
                "The maximum number of reads is a hyper-parameter typically set to 128. ",
                "There are 15 channels in the read tensor. They correspond to the reference sequence data (4),",
                " read sequence data (4), insertions and deletions (2) read flags (4) and mapping quality (1)."
            ),
        }
    }

    pub fn isReadsRequired(self) -> bool {
        self == Self::read_tensor
    }

    pub fn getChannels(self) -> i32 {
        match self {
            Self::reference => 4,
            Self::read_tensor => 15,
        }
    }
}
