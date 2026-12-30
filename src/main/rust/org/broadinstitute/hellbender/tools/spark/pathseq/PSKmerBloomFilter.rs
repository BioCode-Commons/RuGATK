//! PathSeq Bloom metadata and the GATK 4.7 Kryo object layout.
#![allow(non_snake_case)]
use crate::{
    failure::HtsResult,
    long_bloom_filter::LongBloomFilter,
    long_hopscotch_set::ioFailure,
    ps_kmer_collection::{canonicalizeAndMask, PSKmerCollection},
    ps_kmer_utils::{readHeader, writeHeader},
    sv_kmer_short::SVKmerShort,
};
use std::io::{Read, Write};

pub struct PSKmerBloomFilter {
    kmerSet: LongBloomFilter,
    kmerSize: i32,
    kmerMask: SVKmerShort,
    falsePositiveProbability: f64,
}
impl PSKmerBloomFilter {
    pub fn new(
        kmerSet: LongBloomFilter,
        kmerSize: i32,
        kmerMask: SVKmerShort,
        numElements: i64,
    ) -> Self {
        let falsePositiveProbability = kmerSet.getTheoreticalFPP(numElements);
        Self {
            kmerSet,
            kmerSize,
            kmerMask,
            falsePositiveProbability,
        }
    }
    pub fn serialize(&self, output: &mut impl Write) -> HtsResult<()> {
        writeHeader(output, self.kmerSize, self.kmerMask)?;
        self.kmerSet.serialize(output)?;
        output
            .write_all(&self.falsePositiveProbability.to_be_bytes())
            .map_err(ioFailure)
    }
    pub fn deserialize(input: &mut impl Read, maxCapacity: usize) -> HtsResult<Self> {
        let (kmerSize, kmerMask) = readHeader(input)?;
        let kmerSet = LongBloomFilter::deserialize(input, maxCapacity)?;
        let mut bytes = [0; 8];
        input.read_exact(&mut bytes).map_err(ioFailure)?;
        Ok(Self {
            kmerSet,
            kmerSize,
            kmerMask,
            falsePositiveProbability: f64::from_be_bytes(bytes),
        })
    }
    pub fn equals(&self, other: &Self) -> bool {
        self.kmerSize == other.kmerSize
            && self.kmerMask == other.kmerMask
            && self.kmerSet.equals(&other.kmerSet)
    }
    pub fn hashCode(&self) -> i32 {
        use crate::sv_kmer::SVKmer;
        self.kmerSet
            .hashCode()
            .wrapping_mul(31)
            .wrapping_add(self.kmerSize)
            .wrapping_mul(31)
            .wrapping_add(self.kmerMask.hashCode())
    }
}
impl PSKmerCollection for PSKmerBloomFilter {
    fn contains(&self, rawKmer: SVKmerShort) -> HtsResult<bool> {
        Ok(self
            .kmerSet
            .contains(canonicalizeAndMask(rawKmer, self.kmerSize, self.kmerMask)?))
    }
    fn kmerSize(&self) -> i32 {
        self.kmerSize
    }
    fn getMask(&self) -> SVKmerShort {
        self.kmerMask
    }
    fn getFalsePositiveProbability(&self) -> f64 {
        self.falsePositiveProbability
    }
}
