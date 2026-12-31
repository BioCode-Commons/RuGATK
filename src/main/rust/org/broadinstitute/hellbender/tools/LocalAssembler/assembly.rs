//! Graph construction for LocalAssembler. Keep occurrence state in the ordered
//! table across rebuilds. Positions in the finished graph belong to its reader.
#![allow(non_snake_case)]
use super::{graph::remove_thin_with, identity::Identities, weldPipes, Contig, Graph, Read, KSIZE};
use crate::{
    failure::{Failure, HtsResult},
    hopscotch_collection::HopscotchEntry,
    hopscotch_set::HopscotchSet,
};
use std::{cell::Cell, collections::HashMap};
const MASK: u64 = (1 << (2 * KSIZE)) - 1;
const TOP: usize = 2 * (KSIZE - 1);
const CALLS: &[u8; 4] = b"ACGT";
fn error(message: impl std::fmt::Display) -> Failure {
    Failure(
        3,
        format!("org.broadinstitute.hellbender.exceptions.GATKException: {message}"),
    )
}
fn call(base: u8) -> Option<u8> {
    match base.to_ascii_uppercase() {
        b'A' => Some(0),
        b'C' => Some(1),
        b'G' => Some(2),
        b'T' => Some(3),
        _ => None,
    }
}
#[derive(Copy, Clone, PartialEq, Eq, Hash)]
struct Kmer(u64);
impl Kmer {
    fn rc(self) -> Self {
        // Restore the order of the two bits within each reversed pair.
        let v = !self.0.reverse_bits();
        let even = 0x5555_5555_5555_5555;
        Self((((v & even) << 1) | ((v >> 1) & even)) >> (64 - 2 * KSIZE))
    }
    fn canonical(self) -> Self {
        if self.0 & (1 << KSIZE) == 0 {
            self
        } else {
            self.rc()
        }
    }
    fn adjacent(self, next: bool, c: u8) -> Self {
        if next {
            Self(((self.0 << 2) & MASK) | u64::from(c))
        } else {
            Self((self.0 >> 2) | (u64::from(c) << TOP))
        }
    }
    fn first(self) -> u8 {
        (self.0 >> TOP) as u8
    }
    fn last(self) -> u8 {
        (self.0 & 3) as u8
    }
    fn sequence(self) -> String {
        (0..KSIZE)
            .rev()
            .map(|i| CALLS[((self.0 >> (2 * i)) & 3) as usize] as char)
            .collect()
    }
}
struct Adjacency {
    key: Kmer,
    links: [Cell<u8>; 2],
    observations: Cell<i32>,
    assigned: Cell<bool>,
}
impl HopscotchEntry for Adjacency {
    const REHASH_RETRY: bool = true;
    type Key = u64;
    fn toKey(&self) -> &u64 {
        &self.key.0
    }
    fn keyHash(key: &u64) -> i32 {
        (*key ^ (*key >> 32)) as i32
    }
    // KmerSet overrides hashToIndex. Contig IDs follow this table's iteration.
    fn bucket(key: &u64, capacity: usize) -> usize {
        ((key.wrapping_mul(241) & i64::MAX as u64) % capacity as u64) as usize
    }
}
impl Adjacency {
    fn link(&self, k: Kmer, next: bool, c: u8) {
        let reverse = k != self.key;
        let slot = &self.links[usize::from(next ^ reverse)];
        let bit = if reverse { 3 - c } else { c };
        slot.set(slot.get() | (1 << bit));
    }
    fn mask(&self, k: Kmer, next: bool) -> u8 {
        let reverse = k != self.key;
        let mask = self.links[usize::from(next ^ reverse)].get();
        if reverse {
            mask.reverse_bits() >> 4
        } else {
            mask
        }
    }
    fn sole(&self, k: Kmer, next: bool) -> Option<Kmer> {
        let m = self.mask(k, next);
        m.is_power_of_two()
            .then(|| k.adjacent(next, m.trailing_zeros() as u8))
    }
}
pub(super) struct Assembly {
    nodes: HopscotchSet<Adjacency>,
}
impl Assembly {
    pub(super) fn new(region_size: i32) -> HtsResult<Self> {
        Ok(Self {
            nodes: HopscotchSet::new(region_size.wrapping_mul(10)),
        })
    }
    fn node(&self, k: Kmer) -> HtsResult<&Adjacency> {
        self.nodes
            .find(&k.canonical().0)
            .ok_or_else(|| error("missing kmer adjacency"))
    }
    pub(super) fn kmerizeReads(&mut self, reads: &[Read], q_min: i8) -> HtsResult<()> {
        for read in reads {
            self.load(&read.bases, Some((&read.quals, q_min)), 1)?;
        }
        Ok(())
    }
    pub(super) fn add_gap(&mut self, bases: &[u8], count: i32) -> HtsResult<()> {
        self.load(bases, None, count)
    }
    fn load(&mut self, bases: &[u8], quality: Option<(&[u8], i8)>, count: i32) -> HtsResult<()> {
        let mut filled = 0;
        let mut k = Kmer(0);
        for (i, &base) in bases.iter().enumerate() {
            if let Some((q, threshold)) = quality {
                let value=q.get(i).ok_or_else(||Failure(3,format!("java.lang.ArrayIndexOutOfBoundsException: Index {i} out of bounds for length {}",q.len())))?;
                if (*value as i8) < threshold {
                    filled = 0;
                    continue;
                }
            }
            let Some(c) = call(base) else {
                if quality.is_none() {
                    return Err(error("unexpected base call in string to kmerize."));
                }
                filled = 0;
                continue;
            };
            let prev = k;
            k = k.adjacent(true, c);
            filled += 1;
            if filled < KSIZE {
                continue;
            }
            let key = k.canonical();
            if !self.nodes.contains(&key.0) {
                self.nodes.add(Adjacency {
                    key,
                    links: Default::default(),
                    observations: Cell::new(0),
                    assigned: Cell::new(false),
                })?;
            }
            let here = self.node(k)?;
            // Gap endpoints are already observed. Only the new links count there.
            if quality.is_some() || (filled > KSIZE && i + 1 < bases.len()) {
                here.observations
                    .set(here.observations.get().wrapping_add(count));
            }
            if filled > KSIZE {
                self.node(prev)?.link(prev, true, c);
                here.link(k, false, prev.first());
            }
        }
        Ok(())
    }
    fn boundary(&self, node: &Adjacency, next: bool) -> HtsResult<bool> {
        let Some(peer) = node.sole(node.key, next) else {
            return Ok(true);
        };
        Ok(peer == node.key.rc() || self.node(peer)?.mask(peer, !next).count_ones() > 1)
    }
    fn contig(&self, first: Kmer) -> HtsResult<(Contig, Kmer)> {
        let mut cursor = self.node(first)?;
        let initial = cursor.observations.get();
        let mut max = initial;
        let mut last = first;
        let mut sequence = first.sequence();
        cursor.assigned.set(true);
        while let Some(next) = cursor.sole(last, true) {
            if next == first || next == last.rc() {
                break;
            }
            let peer = self.node(next)?;
            if !peer.mask(next, false).is_power_of_two() {
                break;
            }
            if peer.assigned.replace(true) {
                return Err(error("Internal error: overwriting kmer contig and offset."));
            }
            sequence.push(CALLS[next.last() as usize] as char);
            max = max.max(peer.observations.get());
            last = next;
            cursor = peer;
        }
        Ok((
            Contig {
                sequence,
                max_observations: max,
                first_observations: initial,
                last_observations: cursor.observations.get(),
                predecessors: Vec::new(),
                successors: Vec::new(),
            },
            last,
        ))
    }
    fn buildContigs(&self) -> HtsResult<(Graph, Vec<(Kmer, Kmer)>)> {
        let mut graph = Graph::new();
        let mut ends = Vec::new();
        for node in self.nodes.iterator() {
            node.assigned.set(false);
        }
        // Give unbranched circles IDs only after processing all endpoints.
        for circles in [false, true] {
            for node in self.nodes.iterator() {
                if node.assigned.get() {
                    continue;
                }
                let first = if circles || self.boundary(node, false)? {
                    node.key
                } else if self.boundary(node, true)? {
                    node.key.rc()
                } else {
                    continue;
                };
                let (contig, last) = self.contig(first)?;
                ends.push((first, last));
                let id = i32::try_from(ends.len()).map_err(|_| error("too many contigs"))?;
                graph.insert(id, contig);
            }
        }
        Ok((graph, ends))
    }
    fn connectContigs(&self, graph: &mut Graph, ends: &[(Kmer, Kmer)]) -> HtsResult<()> {
        let mut index = HashMap::with_capacity(ends.len() * 2);
        for (&id, &(first, last)) in graph.keys().zip(ends) {
            let reverse = last.rc();
            index.entry(first).or_insert((id, first == reverse));
            if first != reverse {
                index.entry(reverse).or_insert((!id, false));
            }
        }
        for (contig, &(first, last)) in graph.values_mut().zip(ends) {
            for (k, next, links) in [
                (first, false, &mut contig.predecessors),
                (last, true, &mut contig.successors),
            ] {
                let mask = self.node(k)?.mask(k, next);
                for c in 0..4 {
                    if mask & (1 << c) == 0 {
                        continue;
                    }
                    let adjacent = k.adjacent(next, c);
                    let key = if next { adjacent } else { adjacent.rc() };
                    let &(id, both) = index
                        .get(&key)
                        .ok_or_else(|| error("missing contig end kmer"))?;
                    if both {
                        links.extend([id, !id]);
                    } else {
                        links.push(if next { id } else { !id });
                    }
                }
            }
        }
        Ok(())
    }
    fn discard(&mut self, removed: Vec<(i32, Contig)>, ends: &[(Kmer, Kmer)]) -> HtsResult<()> {
        if removed.is_empty() {
            return Ok(());
        }
        // Match the original forward removal order within each deleted contig.
        for (id, contig) in removed {
            let mut k = ends[(id - 1) as usize].0;
            self.nodes.remove(&k.canonical().0);
            for &base in &contig.sequence.as_bytes()[KSIZE..] {
                k = k.adjacent(
                    true,
                    call(base).ok_or_else(|| error("invalid contig sequence"))?,
                );
                self.nodes.remove(&k.canonical().0);
            }
        }
        // Drop references to deleted keys before any subsequent gap insertion.
        for node in self.nodes.iterator() {
            for next in [false, true] {
                let slot = &node.links[usize::from(next)];
                let mut pending = slot.get();
                while pending != 0 {
                    let c = pending.trailing_zeros() as u8;
                    let peer = node.key.adjacent(next, c);
                    if !self.nodes.contains(&peer.canonical().0) {
                        slot.set(slot.get() & !(1 << c));
                    }
                    pending &= pending - 1;
                }
            }
        }
        Ok(())
    }
    pub(super) fn createAssembly(
        &mut self,
        min_thin: i32,
        ids: &mut Identities,
    ) -> HtsResult<(Graph, Vec<i32>)> {
        let (mut graph, ends) = self.buildContigs()?;
        self.connectContigs(&mut graph, &ends)?;
        let mut order: Vec<i32> = graph.keys().copied().collect();
        let removed = remove_thin_with(&mut graph, &mut order, min_thin, |id| {
            ids.get(id);
        })
        .map_err(error)?;
        self.discard(removed, &ends)?;
        for (id, _, _) in weldPipes(&mut graph, &mut order).map_err(error)? {
            ids.replace(id);
        }
        Ok((graph, order))
    }
}
