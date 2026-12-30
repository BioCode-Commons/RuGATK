//! Native PathSeq k-mer membership contract. Canonicalization precedes masking.
#![allow(non_snake_case)]
use crate::{
    failure::{Failure, HtsResult},
    sv_kmer::SVKmer,
    sv_kmer_short::SVKmerShort,
};

pub trait PSKmerCollection {
    fn contains(&self, rawKmer: SVKmerShort) -> HtsResult<bool>;
    fn kmerSize(&self) -> i32;
    fn getMask(&self) -> SVKmerShort;
    fn getFalsePositiveProbability(&self) -> f64;
}

pub fn canonicalizeAndMask(val: SVKmerShort, kmerSize: i32, mask: SVKmerShort) -> HtsResult<i64> {
    val.canonical(kmerSize)
        .map(|v| v.mask(mask).getLong())
        .map_err(|message| Failure(3, format!("java.lang.IllegalArgumentException: {message}")))
}
