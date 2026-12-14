//! CIGAR and signed reference offset returned by GATK SmithWatermanAlignment.

use std::fmt;

#[derive(Clone, Copy, Debug, Eq, PartialEq)]
pub enum Operator {
    Match,
    Insertion,
    Deletion,
    SoftClip,
}

impl Operator {
    fn symbol(self) -> char {
        match self {
            Self::Match => 'M',
            Self::Insertion => 'I',
            Self::Deletion => 'D',
            Self::SoftClip => 'S',
        }
    }
}

#[derive(Clone, Copy, Debug, Eq, PartialEq)]
pub struct CigarElement {
    pub length: usize,
    pub operator: Operator,
}

#[derive(Clone, Debug, Eq, PartialEq)]
pub struct Alignment {
    pub cigar: Vec<CigarElement>,
    pub alignment_offset: i32,
}

impl Alignment {
    pub fn cigar_string(&self) -> String {
        self.cigar.iter().map(ToString::to_string).collect()
    }
}

impl fmt::Display for CigarElement {
    fn fmt(&self, f: &mut fmt::Formatter<'_>) -> fmt::Result {
        write!(f, "{}{}", self.length, self.operator.symbol())
    }
}
