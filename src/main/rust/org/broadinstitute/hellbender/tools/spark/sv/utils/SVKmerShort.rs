//! A single Java long stores the 2K bits of an SV k-mer for K in 1..=31.
#![allow(non_snake_case)]

use crate::sv_annotation_utils::fnvLong64;
use crate::sv_kmer::{mask, reverseComplement, writeBases, Base, SVKmer};

#[derive(Clone, Copy, Debug, Default, Eq, Hash, Ord, PartialEq, PartialOrd)]
pub struct SVKmerShort {
    valLow: i64,
}

impl SVKmerShort {
    pub fn new(kSize: i32) -> Result<Self, &'static str> {
        if !(1..32).contains(&kSize) {
            return Err("Kmer length must be between 1 and 31.");
        }
        Ok(Self::default())
    }

    pub fn fromLong(valLow: i64) -> Self {
        Self { valLow }
    }

    pub fn serialize(self) -> [u8; 8] {
        self.valLow.to_be_bytes()
    }

    pub fn deserialize(bytes: [u8; 8]) -> Self {
        Self::fromLong(i64::from_be_bytes(bytes))
    }

    pub fn getLong(self) -> i64 {
        self.valLow
    }

    pub fn equals(self, that: Self) -> bool {
        self == that
    }

    pub fn getMask(positions: &[i8], kSize: i32) -> Self {
        let mut bits = 0_i64;
        for &pos in positions {
            let shift = kSize.wrapping_sub(i32::from(pos) + 1).wrapping_mul(2);
            bits |= 3_i64.wrapping_shl(shift as u32);
        }
        Self::fromLong(!bits)
    }

    pub fn mask(self, mask: Self) -> Self {
        Self::fromLong(self.valLow & mask.valLow)
    }
}

impl SVKmer for SVKmerShort {
    fn successor(self, base: Base, kSize: i32) -> Self {
        let mask = mask(kSize.wrapping_mul(2));
        Self::fromLong(((self.valLow << 2) | base as i64) & mask)
    }

    fn predecessor(self, base: Base, kSize: i32) -> Self {
        let width = kSize.wrapping_mul(2);
        let top = (base as i64).wrapping_shl(width.wrapping_sub(2) as u32);
        Self::fromLong(((self.valLow >> 2) | top) & mask(width))
    }

    fn reverseComplement(self, kSize: i32) -> Self {
        let width = kSize.wrapping_mul(2);
        let compK = 64_u32.wrapping_sub(width as u32);
        Self::fromLong(reverseComplement(self.valLow.wrapping_shl(compK)) & mask(width))
    }

    fn canonical(self, kSize: i32) -> Result<Self, &'static str> {
        if kSize & 1 == 0 {
            return Err("Kmer length must be odd to canonicalize.");
        }
        if self.valLow.wrapping_shr(kSize as u32) & 1 == 0 {
            Ok(self)
        } else {
            Ok(self.reverseComplement(kSize))
        }
    }

    fn firstBase(self, kSize: i32) -> Base {
        let shift = kSize.wrapping_mul(2).wrapping_sub(2);
        Base::fromBits(self.valLow.wrapping_shr(shift as u32))
    }

    fn checkedFirstBase(self, kSize: i32) -> Result<Base, String> {
        let shift = kSize.wrapping_mul(2).wrapping_sub(2);
        Base::fromJavaIndex(self.valLow.wrapping_shr(shift as u32))
    }

    fn lastBase(self) -> Base {
        Base::fromBits(self.valLow)
    }

    fn firstTrimer(self, kSize: i32) -> i32 {
        let shift = kSize.wrapping_mul(2).wrapping_sub(6);
        (self.valLow as u64).wrapping_shr(shift as u32) as i32
    }

    fn lastTrimer(self) -> i32 {
        self.valLow as i32 & 0x3f
    }

    fn hashCode(self) -> i32 {
        fnvLong64(2_166_136_261, self.valLow) as i32
    }

    fn toString(self, kSize: i32) -> String {
        let mut out = String::with_capacity(kSize as usize);
        writeBases(self.valLow, kSize, &mut out);
        out
    }
}
