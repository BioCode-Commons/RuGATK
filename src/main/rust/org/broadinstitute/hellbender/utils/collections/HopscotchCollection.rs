//! Insertion, lookup and ordered traversal of GATK's hopscotch multiset.
#![allow(non_snake_case)]
use crate::{failure::{Failure, HtsResult}, set_size_utils::{getLegalSizeAbove, legalSizes}};
use std::sync::Arc;

pub const LOAD_FACTOR: f64 = 0.85;
const SPREADER: i32 = 241;
const HEAD: u8 = 0x80;
const MAX_HOP: usize = 127;

pub(crate) fn capacityForHint(capacity: i32) -> usize {
    let augmented = (f64::from(capacity) / LOAD_FACTOR) as i32;
    legalSizes.iter().copied().find(|&s| s as i32 >= augmented)
        .unwrap_or(legalSizes[legalSizes.len()-1])
}

pub(crate) fn bucketForHash(hash: i32, capacity: usize) -> usize {
    hash.wrapping_mul(SPREADER).rem_euclid(capacity as i32) as usize
}

pub trait HopscotchEntry {
    type Key: ?Sized + Eq;
    fn toKey(&self) -> &Self::Key;
    fn keyHash(key: &Self::Key) -> i32;
    fn bucket(key: &Self::Key, capacity: usize) -> usize {
        bucketForHash(Self::keyHash(key), capacity)
    }
    // findOrAdd rehashes after a resize, whereas add reuses the old slot.
    const REHASH_RETRY: bool = false;
}

fn illegalState(message: impl std::fmt::Display) -> Failure {
    Failure(3, format!("java.lang.IllegalStateException: {message}"))
}

pub struct HopscotchCollection<T: HopscotchEntry> {
    size: usize,
    buckets: Vec<Option<Arc<T>>>,
    // Bit 7 marks a chain head. The remaining bits are the forward link,
    // or zero at the end of a chain. Empty slots always have status 0.
    status: Vec<u8>,
    entryCollides: fn(&T, &T) -> bool,
}

impl<T: HopscotchEntry> HopscotchCollection<T> {
    pub fn new(capacity: i32) -> Self {
        Self::withCollisionTest(capacity, |_, _| false)
    }
    pub(crate) fn withCollisionTest(capacity: i32, entryCollides: fn(&T,&T)->bool) -> Self {
        let capacity = capacityForHint(capacity);
        Self::withCapacity(capacity, entryCollides)
    }
    fn withCapacity(capacity: usize, entryCollides: fn(&T,&T)->bool) -> Self {
        Self { size: 0, buckets: vec![None;capacity], status: vec![0;capacity], entryCollides }
    }
    pub fn size(&self) -> usize { self.size }
    pub fn capacity(&self) -> usize { self.buckets.len() }
    pub fn isEmpty(&self) -> bool { self.size == 0 }
    pub fn clear(&mut self) {
        self.size = 0;
        self.buckets.fill(None);
        self.status.fill(0);
    }
    fn hashToIndex(&self, key: &T::Key) -> usize {
        T::bucket(key, self.capacity())
    }
    fn isChainHead(&self, index: usize) -> bool { self.status[index] & HEAD != 0 }
    fn getOffset(&self, index: usize) -> usize { usize::from(self.status[index] & !HEAD) }
    fn getIndex(&self, index: usize, offset: usize) -> usize {
        let i = index + offset;
        if i >= self.capacity() { i - self.capacity() } else { i }
    }
    fn getIndexDiff(&self, first: usize, second: usize) -> usize {
        if second < first { self.capacity() - first + second } else { second - first }
    }
    fn chain(&self, index: usize) -> impl Iterator<Item=&T> {
        std::iter::successors(self.isChainHead(index).then_some(index), move |&i| {
            let hop = self.getOffset(i);
            (hop != 0).then(|| self.getIndex(i, hop))
        }).map(|i| self.buckets[i].as_deref().expect("occupied chain"))
    }
    pub fn findEach<'a>(&'a self, key: &'a T::Key) -> impl Iterator<Item=&'a T> {
        self.chain(self.hashToIndex(key)).filter(move |e| e.toKey() == key)
    }
    pub fn find(&self, key: &T::Key) -> Option<&T> {
        self.chain(self.hashToIndex(key)).find(|e| e.toKey() == key)
    }
    pub fn contains(&self, key: &T::Key) -> bool { self.find(key).is_some() }
    pub fn iterator(&self) -> impl Iterator<Item=&T> {
        (0..self.capacity()).flat_map(|i| self.chain(i))
    }
    pub fn chainHeads(&self) -> impl Iterator<Item=&T> {
        self.buckets.iter().enumerate().filter(|(i,_)| self.isChainHead(*i))
            .filter_map(|(_,e)|e.as_deref())
    }
    pub fn squatters(&self) -> impl Iterator<Item=&T> {
        self.buckets.iter().enumerate().filter(|(i,_)| !self.isChainHead(*i))
            .filter_map(|(_,e)|e.as_deref())
    }
    pub fn add(&mut self, entry:T) -> HtsResult<bool> {
        if self.size == self.capacity() { self.resize()?; }
        let bucket = self.hashToIndex(entry.toKey());
        let target = match self.insert(&entry, bucket, self.entryCollides) {
            Ok(target) => target,
            // A broken chain is different from an otherwise valid table
            // that ran out of free buckets within the hop distance.
            Err(error) if error.0 == 69 => return Err(error),
            Err(_) => {
                self.resize()?;
                let bucket = if T::REHASH_RETRY { self.hashToIndex(entry.toKey()) } else { bucket };
                self.insert(&entry, bucket, self.entryCollides)?
            }
        };
        let Some(target) = target else { return Ok(false); };
        // Allocate only after accepting the entry. A normal add has one owner.
        self.buckets[target] = Some(Arc::new(entry));
        self.size += 1;
        Ok(true)
    }
    // Link the slot first. The caller then fills it with an owned entry on
    // add or a shared entry on resize, without cloning rejected entries.
    fn insert(&mut self, entry:&T, bucket:usize, collides:fn(&T,&T)->bool) -> HtsResult<Option<usize>> {
        if self.buckets[bucket].is_some() && !self.isChainHead(bucket) { self.evict(bucket)?; }
        let target = if self.buckets[bucket].is_none() {
            self.status[bucket] = HEAD;
            bucket
        } else {
            let mut end = bucket;
            loop {
                if collides(self.buckets[end].as_deref().expect("occupied chain"), entry) {
                    return Ok(None);
                }
                let offset = self.getOffset(end);
                if offset == 0 { break; }
                end = self.getIndex(end,offset);
            }
            self.insertIntoChain(bucket, end)?
        };
        Ok(Some(target))
    }
    fn findEmptyBucket(&self, mut i:usize) -> usize {
        loop {
            i = self.getIndex(i,1);
            if self.buckets[i].is_none() { return i; }
        }
    }
    fn insertIntoChain(&mut self, bucket:usize, end:usize) -> HtsResult<usize> {
        let endDistance = self.getIndexDiff(bucket, end);
        let mut empty = self.findEmptyBucket(bucket);
        let mut distance = self.getIndexDiff(bucket,empty);
        while distance > endDistance + MAX_HOP {
            empty = self.hopscotch(bucket,empty)?;
            distance = self.getIndexDiff(bucket,empty);
        }
        if distance > endDistance {
            self.status[end] += (distance-endDistance) as u8;
        } else {
            self.linkIntoChain(bucket,empty)?;
        }
        Ok(empty)
    }
    fn linkIntoChain(&mut self, mut i:usize, empty:usize) -> HtsResult<()> {
        let mut remaining = self.getIndexDiff(i, empty);
        loop {
            let offset = self.getOffset(i);
            if offset >= remaining {
                self.status[i] -= (offset - remaining) as u8;
                self.status[empty] = (offset - remaining) as u8;
                return Ok(());
            }
            if offset == 0 {
                // If a resize left a displaced entry in a different chain,
                // the original loop would keep advancing by zero forever.
                // Never produce groups from a table with an unreachable link.
                return Err(Failure(69, "HopscotchCollection: encountered the end of the chain before the target bucket.".into()));
            }
            remaining -= offset;
            i = self.getIndex(i,offset);
        }
    }
    fn evict(&mut self, evictee: usize) -> HtsResult<()> {
        let bucket = self.hashToIndex(self.buckets[evictee].as_deref().expect("occupied target").toKey());
        let offset = self.getIndexDiff(bucket, evictee);
        let mut empty = self.findEmptyBucket(bucket);
        let mut from = bucket;
        loop {
            while self.getIndexDiff(bucket, empty) > offset { empty = self.hopscotch(from,empty)?; }
            if empty == evictee { return Ok(()); }
            from = empty;
            self.linkIntoChain(bucket,empty)?;
            let mut prev = bucket;
            let mut next = self.getIndex(prev,self.getOffset(prev));
            while self.getOffset(next) != 0 {
                prev = next;
                next = self.getIndex(next,self.getOffset(next));
            }
            self.buckets[empty] = self.buckets[next].take();
            self.status[next] = 0;
            self.status[prev] &= HEAD;
            empty = next;
        }
    }
    fn failedHop(&self) -> Failure {
        illegalState(format!("Hopscotching failed at load factor {}",self.size as f64 / self.capacity() as f64))
    }
    fn hopscotch(&mut self, from:usize, empty:usize) -> HtsResult<usize> {
        let distance = self.getIndexDiff(from, empty);
        for offset in (2..=MAX_HOP).rev() {
            let i = self.getIndex(empty,self.capacity()-offset);
            let hop = self.getOffset(i);
            if hop != 0 && hop < offset && offset-hop < distance {
                let toMove = self.getIndex(i,hop);
                self.moveBucket(i,toMove,empty);
                return Ok(toMove);
            }
        }
        Err(self.failedHop())
    }
    fn moveBucket(&mut self, mut pred:usize, moved:usize, empty:usize) {
        let mut distance = self.getIndexDiff(moved,empty);
        let mut next = self.getOffset(moved);
        if next == 0 || next > distance {
            self.status[pred] += distance as u8;
        } else {
            self.status[pred] += next as u8;
            distance -= next;
            pred = self.getIndex(moved,next);
            next = self.getOffset(pred);
            while next != 0 && next < distance {
                distance -= next;
                pred = self.getIndex(pred,next);
                next = self.getOffset(pred);
            }
            self.status[pred] = distance as u8;
        }
        if next != 0 { self.status[empty] = (next - distance) as u8; }
        self.buckets[empty] = self.buckets[moved].take();
        self.status[moved] = 0;
    }
    fn resize(&mut self) -> HtsResult<()> {
        let newCapacity = getLegalSizeAbove(self.capacity() as i64,1.0)?;
        let mut new = Self::withCapacity(newCapacity,self.entryCollides);
        let mut i = 0;
        loop {
            if let Some(e) = &self.buckets[i] {
                let bucket = new.hashToIndex(e.toKey());
                match new.insert(e, bucket, |_,_| false) {
                    Ok(Some(target)) => {
                        // Keep the old table intact until the resize succeeds.
                        new.buckets[target] = Some(Arc::clone(e));
                        new.size += 1;
                    }
                    Ok(None) => unreachable!("resizing allows all entries"),
                    Err(error) if error.0 == 69 => return Err(error),
                    Err(_) => return Err(illegalState(format!(
                        "Hopscotching failed at load factor {}, and resizing didn't help.",
                        self.size as f64 / self.capacity() as f64
                    ))),
                }
            }
            i = (i+127)%self.capacity();
            if i == 0 { break; }
        }
        if self.size != new.size { return Err(illegalState("Lost some elements during resizing.")); }
        *self = new;
        Ok(())
    }
}

impl<T: HopscotchEntry> HopscotchCollection<T> {
    /// Removal retains the chain head and replaces a non-tail entry
    /// with the tail. Shifting intervening items would change iteration.
    fn removeAtIndex(&mut self, index: usize, predecessor: Option<usize>) -> T {
        let removed = self.buckets[index].take().expect("occupied bucket");
        let mut last = index;
        let mut previous = predecessor;
        while self.getOffset(last) != 0 {
            previous = Some(last);
            last = self.getIndex(last, self.getOffset(last));
        }
        if last != index {
            self.buckets[index] = self.buckets[last].take();
        }
        self.status[last] = 0;
        if let Some(i) = previous {
            self.status[i] &= HEAD;
        }
        self.size -= 1;
        // No Arc escapes the table and a resize has finished before removal.
        Arc::try_unwrap(removed).unwrap_or_else(|_| unreachable!("shared table entry"))
    }

    pub fn take(&mut self, key: &T::Key) -> Option<T> {
        let mut index = self.hashToIndex(key);
        if !self.isChainHead(index) { return None; }
        let mut predecessor = None;
        loop {
            let item = self.buckets[index].as_deref()?;
            if item.toKey() == key {
                return Some(self.removeAtIndex(index, predecessor));
            }
            let distance = self.getOffset(index);
            if distance == 0 { return None; }
            predecessor = Some(index);
            index = self.getIndex(index, distance);
        }
    }

    pub fn remove(&mut self, key: &T::Key) -> bool { self.take(key).is_some() }
}
