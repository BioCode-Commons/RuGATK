//! End of a read, CIGAR, or aligned contig.
#[derive(Debug, Clone, Copy, PartialEq, Eq)]
pub enum Tail {
    LEFT,
    RIGHT,
}
