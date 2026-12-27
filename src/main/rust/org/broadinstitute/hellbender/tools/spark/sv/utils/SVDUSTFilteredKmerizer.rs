//! Rolling DUST score for the fixed-size windows used in SV discovery.
#![allow(non_snake_case)]

use crate::{
    sv_kmer::{Base, SVKmer},
    sv_kmerizer::{CharSequence, SVKmerizer, EXHAUSTED},
};
use std::iter::FusedIterator;

pub struct SVDUSTFilteredKmerizer<'a, K: SVKmer> {
    state: SVKmerizer<'a, K>,
    maxDUSTScore: i32,
    trimerCounts: [i32; 64],
    curDUSTScore: i32,
}

impl<'a, K: SVKmer> SVDUSTFilteredKmerizer<'a, K> {
    pub fn new(seq: &'a [u8], kSize: i32, maxDUSTScore: i32, kmer: K) -> Result<Self, String> {
        Self::withSeed(CharSequence::Bytes(seq.iter()), kSize, maxDUSTScore, kmer)
    }

    pub fn fromUtf16(
        seq: &'a [u16],
        kSize: i32,
        maxDUSTScore: i32,
        kmer: K,
    ) -> Result<Self, String> {
        Self::withSeed(CharSequence::Utf16(seq.iter()), kSize, maxDUSTScore, kmer)
    }

    fn withSeed(
        seq: CharSequence<'a>,
        kSize: i32,
        maxDUSTScore: i32,
        kmer: K,
    ) -> Result<Self, String> {
        if kSize < 4 {
            return Err("kmer size must be at least 4 for this filter to work properly.".into());
        }
        // Only the supplied seed can carry bits outside the declared width.
        // An empty input never indexes the table in the Java implementation.
        let has_input = match &seq {
            CharSequence::Bytes(it) => it.len() != 0,
            CharSequence::Utf16(it) => it.len() != 0,
        };
        if has_input {
            kmer.checkedFirstTrimerIndex(kSize)?;
        }
        let polyACount = kSize - 2;
        let mut trimerCounts = [0; 64];
        trimerCounts[0] = polyACount;
        let mut iter = Self {
            state: SVKmerizer::unprimed(seq, kSize, 1),
            maxDUSTScore,
            trimerCounts,
            curDUSTScore: polyACount.wrapping_mul(polyACount - 1) / 2,
        };
        iter.state.nextKmer = iter.nextKmer(kmer, 0);
        Ok(iter)
    }

    pub fn hasNext(&self) -> bool {
        self.state.hasNext()
    }

    pub fn nextOrError(&mut self) -> Result<K, &'static str> {
        self.next().ok_or(EXHAUSTED)
    }

    pub fn stream(seq: &'a [u8], kSize: i32, maxDUSTScore: i32, kmer: K) -> Result<Self, String> {
        Self::new(seq, kSize, maxDUSTScore, kmer)
    }

    pub fn streamUtf16(
        seq: &'a [u16],
        kSize: i32,
        maxDUSTScore: i32,
        kmer: K,
    ) -> Result<Self, String> {
        Self::fromUtf16(seq, kSize, maxDUSTScore, kmer)
    }

    pub fn canonicalStream(
        seq: &'a [u8],
        kSize: i32,
        maxDUSTScore: i32,
        kmer: K,
    ) -> Result<impl Iterator<Item = Result<K, &'static str>> + 'a, String>
    where
        K: 'a,
    {
        Ok(Self::stream(seq, kSize, maxDUSTScore, kmer)?.canonicalized())
    }

    pub fn canonicalStreamUtf16(
        seq: &'a [u16],
        kSize: i32,
        maxDUSTScore: i32,
        kmer: K,
    ) -> Result<impl Iterator<Item = Result<K, &'static str>> + 'a, String>
    where
        K: 'a,
    {
        Ok(Self::fromUtf16(seq, kSize, maxDUSTScore, kmer)?.canonicalized())
    }

    fn canonicalized(self) -> impl Iterator<Item = Result<K, &'static str>> + 'a
    where
        K: 'a,
    {
        let kSize = self.state.kSize;
        self.map(move |km| km.canonical(kSize))
    }

    fn nextKmer(&mut self, initialKmer: K, mut validBaseCount: i32) -> Option<K> {
        let mut result = initialKmer;
        let kSize = self.state.kSize;
        for base in self.state.seq.by_ref() {
            // The score counts pairs of identical trimers. Remove the old
            // leading trimer before counting matches for the trailing one.
            let outgoing = &mut self.trimerCounts[result.firstTrimer(kSize) as usize];
            *outgoing = outgoing.wrapping_sub(1);
            self.curDUSTScore = self.curDUSTScore.wrapping_sub(*outgoing);

            let b = match base {
                Some(b) => b,
                None => {
                    // Keep advancing the DUST window across an ambiguous base.
                    validBaseCount = -1;
                    Base::A
                }
            };
            result = result.successor(b, kSize);
            let incoming = &mut self.trimerCounts[result.lastTrimer() as usize];
            self.curDUSTScore = self.curDUSTScore.wrapping_add(*incoming);
            *incoming = incoming.wrapping_add(1);
            validBaseCount = validBaseCount.wrapping_add(1);
            if validBaseCount >= kSize && self.curDUSTScore <= self.maxDUSTScore {
                return Some(result);
            }
        }
        None
    }
}

impl<K: SVKmer> Iterator for SVDUSTFilteredKmerizer<'_, K> {
    type Item = K;

    fn next(&mut self) -> Option<K> {
        let result = self.state.nextKmer?;
        self.state.nextKmer = self.nextKmer(result, self.state.kAdvance);
        Some(result)
    }
}

impl<K: SVKmer> FusedIterator for SVDUSTFilteredKmerizer<'_, K> {}
