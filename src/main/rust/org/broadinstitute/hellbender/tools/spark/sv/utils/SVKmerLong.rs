//! Two signed Java longs, each holding K bits. The order of the fields
//! determines both the Kryo payload and the signed lexicographic comparison.
#![allow(non_snake_case)]

use crate::sv_annotation_utils::{fnvLong64, FNV64_DEFAULT_SEED};
use crate::sv_kmer::{mask, reverseComplement, writeBases, Base, SVKmer};

#[derive(Clone, Copy, Debug, Default, Eq, Hash, Ord, PartialEq, PartialOrd)]
pub struct SVKmerLong {
    valHigh: i64,
    valLow: i64,
}

impl SVKmerLong {
    pub fn new(kSize: i32) -> Result<Self, &'static str> {
        if !(1..64).contains(&kSize) {
            return Err("Kmer length must be between 1 and 63.");
        }
        Ok(Self::default())
    }

    pub fn serialize(self) -> [u8; 16] {
        let mut bytes = [0; 16];
        bytes[..8].copy_from_slice(&self.valHigh.to_be_bytes());
        bytes[8..].copy_from_slice(&self.valLow.to_be_bytes());
        bytes
    }

    pub fn deserialize(bytes: [u8; 16]) -> Self {
        Self {
            valHigh: i64::from_be_bytes(bytes[..8].try_into().unwrap()),
            valLow: i64::from_be_bytes(bytes[8..].try_into().unwrap()),
        }
    }

    pub fn equals(self, that: Self) -> bool {
        self == that
    }
}

impl SVKmer for SVKmerLong {
    fn successor(self, base: Base, kSize: i32) -> Self {
        let mask = mask(kSize);
        // Java long shifts use the low six bits of the distance, including K = 1.
        let shift = kSize.wrapping_sub(2) as u32;
        Self {
            valHigh: ((self.valHigh << 2) | self.valLow.wrapping_shr(shift)) & mask,
            valLow: ((self.valLow << 2) | base as i64) & mask,
        }
    }

    fn predecessor(self, base: Base, kSize: i32) -> Self {
        let mask = mask(kSize);
        let shift = kSize.wrapping_sub(2) as u32;
        Self {
            valHigh: ((self.valHigh >> 2) | (base as i64).wrapping_shl(shift)) & mask,
            valLow: ((self.valLow >> 2) | self.valHigh.wrapping_shl(shift)) & mask,
        }
    }

    fn reverseComplement(self, kSize: i32) -> Self {
        let mask = mask(kSize);
        let compK = 64_u32.wrapping_sub(kSize as u32);
        let low = reverseComplement(self.valHigh.wrapping_shl(compK)) & mask;
        if kSize & 1 == 0 {
            return Self {
                valHigh: reverseComplement(self.valLow.wrapping_shl(compK)) & mask,
                valLow: low,
            };
        }
        // The middle base straddles the two words when K is odd.
        let high = reverseComplement(self.valLow.wrapping_shl(compK.wrapping_add(1)));
        Self {
            valHigh: ((high << 1) & mask) ^ ((self.valHigh & 1) ^ 1),
            valLow: low ^ (self.valLow & 1_i64.wrapping_shl(kSize.wrapping_sub(1) as u32)),
        }
    }

    fn canonical(self, kSize: i32) -> Result<Self, &'static str> {
        if kSize & 1 == 0 {
            return Err("Kmer length must be odd to canonicalize.");
        }
        if self.valHigh & 1 == 0 {
            Ok(self)
        } else {
            Ok(self.reverseComplement(kSize))
        }
    }

    fn firstBase(self, kSize: i32) -> Base {
        Base::fromBits(self.valHigh.wrapping_shr(kSize.wrapping_sub(2) as u32))
    }

    fn checkedFirstBase(self, kSize: i32) -> Result<Base, String> {
        Base::fromJavaIndex(self.valHigh.wrapping_shr(kSize.wrapping_sub(2) as u32))
    }

    fn lastBase(self) -> Base {
        Base::fromBits(self.valLow)
    }

    fn firstTrimer(self, kSize: i32) -> i32 {
        (self.valHigh as u64).wrapping_shr(kSize.wrapping_sub(6) as u32) as i32
    }

    fn lastTrimer(self) -> i32 {
        self.valLow as i32 & 0x3f
    }

    fn hashCode(self) -> i32 {
        fnvLong64(fnvLong64(FNV64_DEFAULT_SEED, self.valHigh), self.valLow) as i32
    }

    fn toString(self, kSize: i32) -> String {
        let mut out = String::with_capacity(kSize as usize);
        let lowBases = kSize / 2;
        let high = if kSize & 1 == 0 {
            self.valHigh
        } else {
            // Repeated arithmetic shifts saturate at the sign bit, even if
            // kSize exceeds the width accepted by the validating constructor.
            (self.valHigh << 1) | (self.valLow >> (lowBases * 2).min(63))
        };
        writeBases(high, kSize - lowBases, &mut out);
        writeBases(self.valLow, lowBases, &mut out);
        out
    }
}

impl crate::hopscotch_collection_spark::SparkElement for SVKmerLong {
    const CLASS: &'static str =
        "org.broadinstitute.hellbender.tools.spark.sv.utils.SVKmerLong";

    fn hashCode(&self) -> i32 {
        SVKmer::hashCode(*self)
    }

    fn serialize(&self, out: &mut impl std::io::Write) -> crate::failure::HtsResult<()> {
        out.write_all(&SVKmerLong::serialize(*self))
            .map_err(crate::hopscotch_collection_spark::ioFailure)
    }

    fn deserialize(input: &mut impl std::io::Read) -> crate::failure::HtsResult<Self> {
        let mut bytes = [0; 16];
        input.read_exact(&mut bytes).map_err(crate::hopscotch_collection_spark::ioFailure)?;
        Ok(Self::deserialize(bytes))
    }
}
