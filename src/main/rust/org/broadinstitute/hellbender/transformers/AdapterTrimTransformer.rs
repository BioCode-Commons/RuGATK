//! Select the lowest-mismatch adapter, breaking ties by earliest read position.
#![allow(non_snake_case)]
use crate::{
    clipping_op_native::ClippingOp,
    clipping_representation::ClippingRepresentation,
    failure::HtsResult,
    queryname_sam::{exception, sam_error},
    read_clipper_native::ReadClipper,
    read_transformer::ReadTransformer,
};
use ruhtsjdk::htsjdk::samtools::{util::SequenceUtil, SAMRecord};

pub struct AdapterTrimTransformer {
    maxMismatches: i32,
    minClipLength: i32,
    adapterSequences: Vec<Vec<u16>>,
    prefix: Option<Box<[[u64; 256]; 4]>>,
}

impl AdapterTrimTransformer {
    pub fn new(
        maxMismatches: i32,
        minClipLength: i32,
        adapterSequences: &[impl AsRef<str>],
    ) -> Self {
        let adapterSequences: Vec<Vec<u16>> = adapterSequences
            .iter()
            .map(|s| s.as_ref().encode_utf16().collect())
            .collect();
        // For short mismatch budgets, test four symbols of up to 64 adapters together.
        // A short adapter can throw during charAt, so it needs the original traversal.
        let prefix = if (0..=1).contains(&maxMismatches)
            && minClipLength >= 4
            && (2..=64).contains(&adapterSequences.len())
            && adapterSequences
                .iter()
                .all(|s| s.len() >= minClipLength as usize)
        {
            let mut prefix = Box::new([[0u64; 256]; 4]);
            for (i, seq) in adapterSequences.iter().enumerate() {
                for (map, &symbol) in prefix.iter_mut().zip(seq) {
                    if SequenceUtil::isNoCall(symbol as u8) {
                        for set in map {
                            *set |= 1u64 << i;
                        }
                    } else if symbol <= 127 {
                        // Java promotes read bytes as signed values and chars as unsigned.
                        map[symbol as usize] |= 1u64 << i;
                    }
                }
            }
            Some(prefix)
        } else {
            None
        };
        Self {
            maxMismatches,
            minClipLength,
            adapterSequences,
            prefix,
        }
    }

    fn earliestMatch(&self, bases: &[u8], prefix: &[[u64; 256]; 4]) -> Option<i32> {
        let mut best = None;
        let mut limit = self.maxMismatches;
        for start in 0..=bases.len() - self.minClipLength as usize {
            let tail = &bases[start..];
            let a = prefix[0][tail[0] as usize];
            let b = prefix[1][tail[1] as usize];
            let c = prefix[2][tail[2] as usize];
            let d = prefix[3][tail[3] as usize];
            let exact = a & b & c & d;
            let mut candidates = if limit == 0 {
                exact
            } else {
                (a & b & (c | d)) | ((a | b) & c & d)
            };
            while candidates != 0 {
                let i = candidates.trailing_zeros() as usize;
                candidates &= candidates - 1;
                let mut misses = i32::from(exact & (1u64 << i) == 0);
                if misses > limit {
                    continue;
                }
                for (&base, &symbol) in tail[4..].iter().zip(&self.adapterSequences[i][4..]) {
                    if !SequenceUtil::isNoCall(symbol as u8)
                        && i32::from(base as i8) != i32::from(symbol)
                    {
                        misses += 1;
                        if misses > limit {
                            break;
                        }
                    }
                }
                // Positions are ascending. An equal score at a later position cannot win.
                if misses == 0 {
                    return Some(start as i32);
                }
                if misses <= limit {
                    best = Some(start as i32);
                    limit = 0;
                }
            }
        }
        best
    }
}
impl ReadTransformer for AdapterTrimTransformer {
    fn apply(&self, read: &mut SAMRecord) -> HtsResult<()> {
        let length = read.getReadLength();
        if length < self.minClipLength {
            return Ok(());
        }
        let bases = read
            .tryGetReadBases()
            .map_err(sam_error)?
            .unwrap_or_default();
        let best = if let Some(prefix) = &self.prefix {
            self.earliestMatch(bases, prefix)
        } else {
            let mut bestNumMismatches = self.maxMismatches;
            let mut bestAlignmentStart = length;
            let mut foundAdapter = false;
            for adapterSequence in &self.adapterSequences {
                let mut alignmentLength = self.minClipLength;
                for alignmentStart in (0..=length.wrapping_sub(self.minClipLength)).rev() {
                    let mut numMismatches = 0;
                    for j in 0..alignmentLength {
                        let symbol = *adapterSequence.get(j as usize).ok_or_else(|| {
                            exception(
                                "java.lang.StringIndexOutOfBoundsException",
                                format!("String index out of range: {j}"),
                            )
                        })?;
                        if !SequenceUtil::isNoCall(symbol as u8)
                            && i32::from(bases[(alignmentStart + j) as usize] as i8)
                                != i32::from(symbol)
                        {
                            numMismatches += 1;
                            if numMismatches > self.maxMismatches {
                                break;
                            }
                        }
                    }
                    if numMismatches < bestNumMismatches
                        || (numMismatches == bestNumMismatches
                            && alignmentStart < bestAlignmentStart)
                    {
                        bestNumMismatches = numMismatches;
                        bestAlignmentStart = alignmentStart;
                        foundAdapter = true;
                    }
                    if alignmentLength < adapterSequence.len() as i32 {
                        alignmentLength += 1;
                    }
                }
            }
            foundAdapter.then_some(bestAlignmentStart)
        };
        if let Some(bestAlignmentStart) = best {
            let mut clipper = ReadClipper::default();
            clipper.addOp(ClippingOp {
                start: bestAlignmentStart,
                stop: length,
            });
            clipper.clipRead(read, ClippingRepresentation::HARDCLIP_BASES, false, false)?;
        }
        Ok(())
    }
}
