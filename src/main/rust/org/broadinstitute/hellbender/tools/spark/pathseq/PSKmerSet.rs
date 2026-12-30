//! PathSeq hash-set metadata and the GATK 4.7 Kryo object layout.
#![allow(non_snake_case)]
use crate::{
    failure::HtsResult,
    large_long_hopscotch_set::LargeLongHopscotchSet,
    ps_kmer_collection::{canonicalizeAndMask, PSKmerCollection},
    ps_kmer_utils::{readHeader, writeHeader},
    sv_kmer_short::SVKmerShort,
};
use std::io::{Read, Write};

pub struct PSKmerSet {
    kmerSet: LargeLongHopscotchSet,
    kmerSize: i32,
    kmerMask: SVKmerShort,
}
impl PSKmerSet {
    pub fn new(kmerSet: LargeLongHopscotchSet, kmerSize: i32, kmerMask: SVKmerShort) -> Self {
        Self {
            kmerSet,
            kmerSize,
            kmerMask,
        }
    }
    pub fn getKmerSet(&self) -> &LargeLongHopscotchSet {
        &self.kmerSet
    }
    pub fn iterator(&self) -> impl crate::long_iterator::LongIterator + '_ {
        self.kmerSet.iterator()
    }
    pub fn setSize(&self) -> i64 {
        self.kmerSet.size()
    }
    /// Includes both default Kryo reference markers; the nested set disables
    /// references only while writing its constituent LongHopscotchSet objects.
    pub fn serialize(&self, output: &mut impl Write) -> HtsResult<()> {
        writeHeader(output, self.kmerSize, self.kmerMask)?;
        self.kmerSet.serialize(output)
    }
    pub fn deserialize(input: &mut impl Read, maxCapacity: usize) -> HtsResult<Self> {
        let (kmerSize, kmerMask) = readHeader(input)?;
        Ok(Self::new(
            LargeLongHopscotchSet::deserialize(input, maxCapacity)?,
            kmerSize,
            kmerMask,
        ))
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
impl PSKmerCollection for PSKmerSet {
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
        0.0
    }
}
