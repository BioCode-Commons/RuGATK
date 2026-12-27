//! Position on an indexed contig, ordered first by contig, then position.
#![allow(non_snake_case)]
use std::fmt;

#[derive(Clone, Copy, Debug, Eq, PartialEq, Ord, PartialOrd)]
pub struct SVLocation {
    contig: i32,
    position: i32,
}

impl SVLocation {
    pub fn new(contig: i32, position: i32) -> Self { Self { contig, position } }
    pub fn getContig(self) -> i32 { self.contig }
    pub fn getPosition(self) -> i32 { self.position }

    pub fn hashCode(self) -> i32 {
        let mult = 16_777_619_i32;
        mult.wrapping_mul(mult.wrapping_mul(0x811c9dc5_u32 as i32 ^ self.contig) ^ self.position)
    }

    pub fn compareTo(self, that: Self) -> i32 { self.cmp(&that) as i32 }
}

impl fmt::Display for SVLocation {
    fn fmt(&self, f: &mut fmt::Formatter<'_>) -> fmt::Result {
        write!(f, "{}:{}", self.contig, self.position)
    }
}
