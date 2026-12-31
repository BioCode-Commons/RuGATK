//! Read paths through the LocalAssembler graph after thinning and welding.
#![allow(non_snake_case)]
use super::{assembly::Assembly, Contig, Graph, PathIds, Read, KSIZE};
use crate::{
    base_utils::{getComplement, simpleComplement},
    failure::HtsResult,
    sv_kmer::{Base, SVKmer},
    sv_kmer_short::SVKmerShort,
};
use rupicard_jdk::java::{lang::j_str::JStr, util::hash_map::StringValueMap};
use std::collections::HashMap;

const K: i32 = KSIZE as i32;
const OVERLAP: usize = KSIZE - 1;

// Both offsets are in k-mers. The stop is exclusive in the oriented contig.
#[derive(Clone, Copy)]
struct PathPartContig<'g> {
    contig: &'g Contig,
    id: i32,
    start: usize,
    stop: usize,
}

impl PathPartContig<'_> {
    fn max_stop(self) -> usize {
        self.contig.sequence.len() - OVERLAP
    }

    fn rc(self) -> Self {
        let n = self.max_stop();
        Self {
            id: !self.id,
            start: n - self.stop,
            stop: n - self.start,
            ..self
        }
    }

    fn call(self, idx: usize) -> u8 {
        let seq = self.contig.sequence.as_bytes();
        if self.id < 0 {
            simpleComplement(seq[seq.len() - 1 - idx])
        } else {
            seq[idx]
        }
    }

    fn zeroLengthGap(self) -> Vec<u8> {
        (self.stop..self.stop + OVERLAP)
            .map(|i| self.call(i))
            .collect()
    }
}

enum PathPart<'g> {
    Contig(PathPartContig<'g>),
    // Include the shared overlap, even when no k-mers are missing.
    Gap(Vec<u8>),
}

struct PathBuilder<'g> {
    // Lookup only. The assembly assigns each canonical k-mer to one contig.
    locations: HashMap<SVKmerShort, PathPartContig<'g>>,
    parts: Vec<PathPart<'g>>,
}

impl<'g> PathBuilder<'g> {
    fn new(g: &'g Graph) -> HtsResult<Self> {
        let mut locations = HashMap::with_capacity(
            g.values()
                .map(|c| c.sequence.len().saturating_sub(OVERLAP))
                .sum(),
        );
        for (&id, contig) in g {
            if id <= 0 || contig.sequence.len() < KSIZE {
                return Err("Invalid LocalAssembler contig".into());
            }
            let mut word = SVKmerShort::default();
            for (i, call) in contig.sequence.bytes().enumerate() {
                word = word.successor(
                    Base::fromByte(call).ok_or("Invalid LocalAssembler contig base")?,
                    K,
                );
                if i < OVERLAP {
                    continue;
                }
                let start = i - OVERLAP;
                let part = PathPartContig {
                    contig,
                    id,
                    start,
                    stop: start + 1,
                };
                let key = word.canonical(K)?;
                let position = if key == word { part } else { part.rc() };
                if locations.insert(key, position).is_some() {
                    return Err("Internal error: overwriting kmer contig and offset.".into());
                }
            }
        }
        Ok(Self {
            locations,
            parts: Vec::new(),
        })
    }

    fn processCalls(&mut self, calls: &[u8]) -> HtsResult<&[PathPart<'g>]> {
        self.parts.clear();
        let mut word = SVKmerShort::default();
        for (i, &call) in calls.iter().enumerate() {
            // PathBuilder does not quality-filter or reset on an ambiguous call.
            word = word.successor(Base::fromByte(call).unwrap_or(Base::A), K);
            if i < OVERLAP {
                continue;
            }
            let key = word.canonical(K)?;
            if let Some(&part) = self.locations.get(&key) {
                self.processKmer(if key == word { part } else { part.rc() });
            } else if let Some(PathPart::Gap(sequence)) = self.parts.last_mut() {
                sequence.push(call);
            } else {
                self.parts
                    .push(PathPart::Gap(word.toString(K).into_bytes()));
            }
        }
        Ok(&self.parts)
    }

    fn processKmer(&mut self, next: PathPartContig<'g>) {
        if let Some(PathPart::Contig(prev)) = self.parts.last_mut() {
            let same = prev.id == next.id;
            if same && prev.stop == next.start {
                prev.stop = next.stop;
                return;
            }
            // Wrapping to the same contig starts a new part without a gap.
            let joins = prev.stop == prev.max_stop()
                && next.start == 0
                && (same || prev.contig.neighbors(prev.id, true).any(|x| x == next.id));
            if !joins {
                let gap = prev.zeroLengthGap();
                self.parts.push(PathPart::Gap(gap));
            }
        } else if self.gapIsSquashed(next) {
            return;
        }
        self.parts.push(PathPart::Contig(next));
    }

    fn gapIsSquashed(&mut self, mut next: PathPartContig<'g>) -> bool {
        // A single erroneous call can hide exactly KSIZE consecutive k-mers.
        let [.., PathPart::Contig(prev), PathPart::Gap(sequence)] = self.parts.as_mut_slice()
        else {
            return false;
        };
        if sequence.len() != KSIZE + OVERLAP {
            return false;
        }
        if prev.id == next.id {
            if prev.stop + KSIZE != next.start {
                return false;
            }
            prev.stop = next.stop;
            self.parts.pop();
        } else {
            let end = prev.max_stop();
            if end - prev.stop + next.start != KSIZE {
                return false;
            }
            prev.stop = end;
            next.start = 0;
            self.parts.pop();
            self.parts.push(PathPart::Contig(next));
        }
        true
    }
}

pub(super) fn pathReads(g: &Graph, reads: &[Read]) -> HtsResult<Vec<PathIds>> {
    let mut builder = PathBuilder::new(g)?;
    let mut paths = Vec::with_capacity(reads.len());
    for read in reads {
        let parts = builder.processCalls(&read.bases)?;
        paths.push(
            parts
                .iter()
                .map(|part| match part {
                    PathPart::Contig(p) => Some(p.id),
                    PathPart::Gap(_) => None,
                })
                .collect::<PathIds>(),
        );
    }
    Ok(paths)
}

pub(super) fn fillGaps(
    g: &Graph,
    reads: &[Read],
    min_count: i32,
    assembly: &mut Assembly,
) -> HtsResult<(bool, bool)> {
    let mut builder = PathBuilder::new(g)?;
    let mut counts = StringValueMap::<(Vec<u8>, i32)>::default();
    for read in reads {
        for window in builder.processCalls(&read.bases)?.windows(3) {
            let [PathPart::Contig(left), PathPart::Gap(gap), PathPart::Contig(right)] = window
            else {
                continue;
            };
            let mut bases = Vec::with_capacity(gap.len() + 2);
            bases.push(left.call(left.stop - 1));
            bases.extend_from_slice(gap);
            bases.push(right.call(right.start + OVERLAP));
            let reverse: Vec<u8> = bases
                .iter()
                .rev()
                .map(|&b| getComplement(b).unwrap_or(b'N'))
                .collect();
            if reverse
                .iter()
                .copied()
                .cmp(bases.iter().map(u8::to_ascii_uppercase))
                .is_lt()
            {
                bases = reverse;
            }
            // For non-null counts, merge and computeIfAbsent have the same
            // resize and bin insertion order. That order controls add_gap.
            let key = JStr::from(
                std::str::from_utf8(&bases).map_err(|_| "Invalid LocalAssembler gap base")?,
            );
            let (_, count) = counts.compute_if_absent(Some(key), |_| (bases, 0));
            *count = count.wrapping_add(1);
        }
    }
    drop(builder);
    let mut changed = false;
    for (bases, count) in counts.values() {
        if *count >= min_count {
            assembly.add_gap(bases, *count)?;
            changed = true;
        }
    }
    // The graph index belongs only to this pass. A changed assembly builds
    // a new graph and a fresh set of offsets before pathReads.
    let has_gap = counts.values().next().is_some();
    Ok((changed, has_gap))
}
