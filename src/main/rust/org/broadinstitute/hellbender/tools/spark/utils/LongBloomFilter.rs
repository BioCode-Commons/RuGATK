//! A partitioned Bloom filter for signed 64-bit integers.
#![allow(non_snake_case, non_upper_case_globals)]

use crate::{
    failure::{Failure, HtsResult},
    long_hopscotch_set::{ioFailure, readInt},
    set_size_utils::legalSizes,
    sv_annotation_utils::{fnvLong64, FNV64_DEFAULT_SEED},
};
use rupicard_jdk::java::lang::math;
use std::io::{Read, Write};

const legalBitSizes: &[i64] = &[
    10007, 16411, 32771, 65537, 131101, 262147, 524309, 1048583, 2097169,
    4194319, 8388617, 16777259, 33554467, 67108879, 134217757, 268435459,
    536870923, 1073741827, 2147483659, 4294967311, 8589934609, 17179869209,
    34359738337, 68719476767, 137438953481, 274877906951, 549755813881, 1099511627791,
];
const HASH_SEED_2: i64 = 0x6cebe6dca7f118a6;
const BUCKET_ARRAY_SIZE: i64 = legalSizes[legalSizes.len() - 1] as i64;

#[inline]
fn log(x: f64) -> f64 {
    #[cfg(target_arch = "x86_64")]
    {
        math::log_with_reciprocal(x, crate::math_utils_native::reciprocalEstimate)
    }
    #[cfg(not(target_arch = "x86_64"))]
    {
        x.ln()
    }
}

#[derive(Debug)]
pub struct LongBloomFilter {
    totalBits: i64,
    numHashes: i32,
    totalBuckets: i64,
    buckets: Vec<Vec<u8>>,
}

impl LongBloomFilter {
    pub fn new(numElements: i64, fpp: f64) -> HtsResult<Self> {
        if numElements <= 0 {
            return Err(Failure(3,
                "java.lang.IllegalArgumentException: Number of elements must be greater than 0"
                    .into(),
            ));
        }
        if !(fpp > 0.0 && fpp < 1.0) {
            return Err(Failure(3,
                "java.lang.IllegalArgumentException: False positive probability must be between 0 and 1"
                    .into(),
            ));
        }
        let logFpp = log(fpp);
        let logTwo = log(2.0);
        let optimalNumberOfBits = Self::optimalBits(numElements, logFpp, logTwo);
        let totalBits = legalBitSizes.iter().copied()
            .find(|&bits| bits > optimalNumberOfBits)
            .ok_or_else(|| Failure(3, format!(
                "org.broadinstitute.hellbender.exceptions.GATKException: Could not create Bloom filter with {optimalNumberOfBits} bits"
            )))?;
        let numHashes = (math::ceil_f64(-logFpp / logTwo) as i32).max(1);
        let totalBuckets = (totalBits + 7) / 8;
        let numBucketArrays = totalBuckets / BUCKET_ARRAY_SIZE + 1;
        let finalBucketArraySize = totalBuckets % BUCKET_ARRAY_SIZE;
        let mut buckets = Vec::with_capacity(numBucketArrays as usize);
        for _ in 1..numBucketArrays {
            buckets.push(vec![0; BUCKET_ARRAY_SIZE as usize]);
        }
        // The last partition exists even when the remainder is zero.
        buckets.push(vec![0; finalBucketArraySize as usize]);
        Ok(Self { totalBits, numHashes, totalBuckets, buckets })
    }

    fn optimalBits(numElements: i64, logFpp: f64, logTwo: f64) -> i64 {
        // Java negates the long before promoting it to double.
        math::ceil_f64(numElements.wrapping_neg() as f64 * logFpp / (logTwo * logTwo)) as i64
    }

    pub fn getOptimalNumberOfBits(numElements: i64, fpp: f64) -> i64 {
        Self::optimalBits(numElements, log(fpp), log(2.0))
    }

    pub fn getTheoreticalFPP(&self, numElements: i64) -> f64 {
        self.getTheoreticalFPPWithPow(numElements, f64::powf)
    }

    pub fn getTheoreticalFPPWithPow(
        &self,
        numElements: i64,
        mut pow: impl FnMut(f64, f64) -> f64,
    ) -> f64 {
        let exponent = i64::from(self.numHashes).wrapping_mul(numElements);
        let unset = pow(1.0 - 1.0 / self.totalBits as f64, exponent as f64);
        pow(1.0 - unset, f64::from(self.numHashes))
    }

    /// GATK widens a signed byte before Integer.bitCount. A byte with its
    /// high bit set therefore contributes another 24 bits in this diagnostic.
    pub fn countBits(&self) -> i64 {
        self.buckets.iter().flatten()
            .map(|&b| i64::from(i32::from(b as i8).count_ones()))
            .sum()
    }

    pub fn estimateSize(&self, numBitsSet: i64) -> i64 {
        let bits = self.totalBits as f64;
        (-(bits / f64::from(self.numHashes)) * log(1.0 - numBitsSet as f64 / bits)) as i64
    }

    pub fn add(&mut self, entryValue: i64) -> bool {
        let hash1 = fnvLong64(FNV64_DEFAULT_SEED, entryValue);
        let hash2 = fnvLong64(HASH_SEED_2, entryValue);
        for i in 0..self.numHashes {
            let bit = self.applyHashFunction(i, hash1, hash2);
            self.buckets[Self::bitIndexToBucketArray(bit)][Self::bitIndexToBucketIndex(bit)]
                |= Self::bucketMask(bit);
        }
        true
    }

    pub fn contains(&self, key: i64) -> bool {
        let hash1 = fnvLong64(FNV64_DEFAULT_SEED, key);
        let hash2 = fnvLong64(HASH_SEED_2, key);
        for i in 0..self.numHashes {
            let bit = self.applyHashFunction(i, hash1, hash2);
            let byte = self.buckets[Self::bitIndexToBucketArray(bit)][Self::bitIndexToBucketIndex(bit)];
            if Self::bucketMask(bit) & byte == 0 {
                return false;
            }
        }
        true
    }

    pub fn addAll(&mut self, entryValues: &[i64]) {
        for &value in entryValues {
            self.add(value);
        }
    }

    pub fn containsAll(&self, vals: &[i64]) -> bool {
        vals.iter().all(|&value| self.contains(value))
    }

    #[inline]
    fn applyHashFunction(&self, i: i32, fnvHash1: i64, fnvHash2: i64) -> i64 {
        fnvHash1.wrapping_add(i64::from(i).wrapping_mul(fnvHash2)).rem_euclid(self.totalBits)
    }

    #[inline]
    fn bitIndexToBucketArray(bitIndex: i64) -> usize {
        ((bitIndex >> 3) / BUCKET_ARRAY_SIZE) as usize
    }

    #[inline]
    fn bitIndexToBucketIndex(bitIndex: i64) -> usize {
        ((bitIndex >> 3) % BUCKET_ARRAY_SIZE) as usize
    }

    #[inline]
    fn bucketMask(bitIndex: i64) -> u8 {
        1u8 << (bitIndex & 7)
    }

    pub fn clear(&mut self) {
        for array in &mut self.buckets {
            array.fill(0);
        }
    }

    pub fn isEmpty(&self) -> bool {
        self.buckets.iter().all(|array| array.iter().all(|&b| b == 0))
    }

    pub fn equals(&self, other: &Self) -> bool {
        std::ptr::eq(self, other) || (
            self.totalBits == other.totalBits
                && self.numHashes == other.numHashes
                && self.buckets == other.buckets
        )
    }

    pub fn hashCode(&self) -> i32 {
        let bits = self.totalBits as u64;
        let mut result = (bits ^ (bits >> 32)) as i32;
        result = result.wrapping_mul(31).wrapping_add(self.numHashes);
        for array in &self.buckets {
            let hash = array.iter().fold(1_i32, |h, &byte| {
                h.wrapping_mul(31).wrapping_add(i32::from(byte as i8))
            });
            result = result.wrapping_mul(31).wrapping_add(hash);
        }
        result
    }

    /// Kryo fixed-width payload, excluding any enclosing reference/class metadata.
    pub fn serialize(&self, output: &mut impl Write) -> HtsResult<()> {
        let finalBucketArraySize = (self.totalBuckets % BUCKET_ARRAY_SIZE) as i32;
        output.write_all(&self.totalBits.to_be_bytes()).map_err(ioFailure)?;
        output.write_all(&self.totalBuckets.to_be_bytes()).map_err(ioFailure)?;
        for value in [
            self.buckets.len() as i32, BUCKET_ARRAY_SIZE as i32, finalBucketArraySize, self.numHashes,
        ] {
            output.write_all(&value.to_be_bytes()).map_err(ioFailure)?;
        }
        for array in &self.buckets {
            output.write_all(array).map_err(ioFailure)?;
        }
        Ok(())
    }

    /// Restrict deserialization to layouts produced by the 4.7 constructor.
    /// maxCapacity bounds the bucket bytes before any partitions are allocated.
    pub fn deserialize(input: &mut impl Read, maxCapacity: usize) -> HtsResult<Self> {
        let mut bytes = [0; 8];
        input.read_exact(&mut bytes).map_err(ioFailure)?;
        let totalBits = i64::from_be_bytes(bytes);
        input.read_exact(&mut bytes).map_err(ioFailure)?;
        let totalBuckets = i64::from_be_bytes(bytes);
        let numBucketArrays = readInt(input)?;
        let bucketArraySize = readInt(input)?;
        let finalBucketArraySize = readInt(input)?;
        let numHashes = readInt(input)?;
        if !legalBitSizes.contains(&totalBits)
            || totalBuckets != (totalBits + 7) / 8
            || totalBuckets as u64 > maxCapacity as u64
            || i64::from(numBucketArrays) != totalBuckets / BUCKET_ARRAY_SIZE + 1
            || i64::from(bucketArraySize) != BUCKET_ARRAY_SIZE
            || i64::from(finalBucketArraySize) != totalBuckets % BUCKET_ARRAY_SIZE
            || numHashes <= 0
        {
            return Err(Failure(69, "Invalid or oversized LongBloomFilter payload.".into()));
        }
        let mut buckets = Vec::with_capacity(numBucketArrays as usize);
        for i in 0..numBucketArrays {
            let len = if i == numBucketArrays - 1 { finalBucketArraySize } else { bucketArraySize };
            let mut array = vec![0; len as usize];
            input.read_exact(&mut array).map_err(ioFailure)?;
            buckets.push(array);
        }
        Ok(Self { totalBits, numHashes, totalBuckets, buckets })
    }
}

impl PartialEq for LongBloomFilter {
    fn eq(&self, other: &Self) -> bool {
        self.equals(other)
    }
}

impl Eq for LongBloomFilter {}

pub struct Serializer;

impl Serializer {
    pub fn write(output: &mut impl Write, bloomFilter: &LongBloomFilter) -> HtsResult<()> {
        bloomFilter.serialize(output)
    }

    pub fn read(input: &mut impl Read, maxCapacity: usize) -> HtsResult<LongBloomFilter> {
        LongBloomFilter::deserialize(input, maxCapacity)
    }
}
