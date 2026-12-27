//! GATK's primitive, non-negative long set. The high bit of a key slot
//! distinguishes an occupied slot containing zero from an empty slot.
#![allow(non_snake_case)]
use crate::{
    failure::{Failure, HtsResult},
    long_iterator::LongIterator,
    set_size_utils::{getLegalSizeAbove, legalSizes},
    sv_annotation_utils::{fnvLong64, FNV64_DEFAULT_SEED},
};
use std::io::{self, Read, Write};

const HEAD: u8 = 0x80;
const MAX_HOP: usize = 127;
const NO_ELEMENT_INDEX: usize = usize::MAX;

fn illegalState(message: impl std::fmt::Display) -> Failure {
    Failure(3, format!("java.lang.IllegalStateException: {message}"))
}

pub(crate) fn ioFailure(error: io::Error) -> Failure {
    if error.kind() == io::ErrorKind::UnexpectedEof {
        Failure(3, "com.esotericsoftware.kryo.KryoException: Buffer underflow.".into())
    } else {
        Failure(3, format!("com.esotericsoftware.kryo.KryoException: {error}"))
    }
}

pub(crate) fn readInt(input: &mut impl Read) -> HtsResult<i32> {
    let mut bytes = [0; 4];
    input.read_exact(&mut bytes).map_err(ioFailure)?;
    Ok(i32::from_be_bytes(bytes))
}

#[derive(Debug)]
pub struct LongHopscotchSet {
    size: i32,
    buckets: Vec<i64>,
    // The high bit marks a chain head. The other seven bits are the
    // forward distance to the next entry, or zero at the end of a chain.
    status: Vec<u8>,
}

impl Default for LongHopscotchSet {
    fn default() -> Self {
        Self::new(12_000).expect("default capacity is within the legal size table")
    }
}

impl LongHopscotchSet {
    pub fn new(capacity: i32) -> HtsResult<Self> {
        Ok(Self::withCapacity(getLegalSizeAbove(i64::from(capacity), 1.0)?))
    }

    fn withCapacity(capacity: usize) -> Self {
        Self {
            size: 0,
            buckets: vec![0; capacity],
            status: vec![0; capacity],
        }
    }

    pub fn fromValues(values: &[i64]) -> HtsResult<Self> {
        let mut set = Self::withCapacity(getLegalSizeAbove(values.len() as i64, 1.0)?);
        set.addAll(values)?;
        Ok(set)
    }

    fn getValue(entry: i64) -> i64 {
        entry & i64::MAX
    }

    pub fn longHash(entryVal: i64) -> i32 {
        fnvLong64(FNV64_DEFAULT_SEED, entryVal) as i32
    }

    /// Fixed-width Kryo payload. The enclosing serializer owns reference
    /// markers and class metadata. Chain heads precede displaced entries.
    pub fn serialize(&self, output: &mut impl Write) -> HtsResult<()> {
        output.write_all(&(self.buckets.len() as i32).to_be_bytes()).map_err(ioFailure)?;
        output.write_all(&self.size.to_be_bytes()).map_err(ioFailure)?;
        let mut count = 0;
        for heads in [true, false] {
            for (i, &entry) in self.buckets.iter().enumerate() {
                if self.isChainHead(i) == heads && (heads || entry != 0) {
                    output.write_all(&Self::getValue(entry).to_be_bytes()).map_err(ioFailure)?;
                    count += 1;
                }
            }
        }
        if count != self.size {
            return Err(illegalState(format!(
                "Failed to serialize the expected number of objects: expected={} actual={count}.",
                self.size
            )));
        }
        Ok(())
    }

    /// Limit the number of slots, including growth during reinsertion.
    pub fn deserialize(input: &mut impl Read, maxCapacity: usize) -> HtsResult<Self> {
        let capacity = readInt(input)? as usize;
        let count = readInt(input)?;
        if capacity > maxCapacity || !legalSizes.contains(&capacity)
            || count < 0 || count as usize > capacity
        {
            return Err(Failure(69, "Invalid or oversized LongHopscotchSet payload.".into()));
        }
        let mut set = Self::withCapacity(capacity);
        let mut bytes = [0; 8];
        for _ in 0..count {
            input.read_exact(&mut bytes).map_err(ioFailure)?;
            let key = i64::from_be_bytes(bytes);
            set.addWithLimit(key, Self::longHash(key), maxCapacity)?;
        }
        Ok(set)
    }

    pub fn add(&mut self, entryValue: i64) -> HtsResult<bool> {
        self.addWithHash(entryValue, Self::longHash(entryValue))
    }

    /// The supplied hash is longHash(entryValue), not a bucket index.
    pub fn addWithHash(&mut self, entryValue: i64, hashValue: i32) -> HtsResult<bool> {
        self.addWithLimit(entryValue, hashValue, usize::MAX)
    }

    fn addWithLimit(&mut self, entryValue: i64, hashValue: i32, maxCapacity: usize) -> HtsResult<bool> {
        if entryValue < 0 {
            return Err(Failure(3, "java.lang.IllegalArgumentException: Tried to add negative entry to LongHopScotchSet".into()));
        }
        if self.size as usize == self.buckets.len() {
            self.resize(maxCapacity)?;
        }
        match self.insert(entryValue, hashValue) {
            Err(e) if e.0 == 3 => {
                self.resize(maxCapacity)?;
                // Recompute the bucket from the hash after growing the table.
                self.insert(entryValue, hashValue)
            }
            result => result,
        }
    }

    pub fn clear(&mut self) {
        self.buckets.fill(0);
        self.status.fill(0);
        self.size = 0;
    }

    pub fn capacity(&self) -> i64 {
        self.buckets.len() as i64
    }

    pub fn contains(&self, key: i64) -> bool {
        self.containsWithHash(key, Self::longHash(key))
    }

    pub fn containsWithHash(&self, key: i64, hash: i32) -> bool {
        self.find(key, hash).is_some()
    }

    fn find(&self, key: i64, hash: i32) -> Option<(usize, usize)> {
        let mut i = self.hashToIndex(hash);
        if !self.isChainHead(i) {
            return None;
        }
        let mut prev = NO_ELEMENT_INDEX;
        while Self::getValue(self.buckets[i]) != key {
            let offset = self.getOffset(i);
            if offset == 0 {
                return None;
            }
            prev = i;
            i = self.getIndex(i, offset);
        }
        Some((i, prev))
    }

    pub fn isEmpty(&self) -> bool {
        self.size == 0
    }

    /// Mutable Java-style cursor, including removal of the last item returned.
    pub fn iterator(&mut self) -> impl LongIterator + '_ {
        LongCompleteIterator { cursor: Cursor::new(self), set: self }
    }

    /// Read-only traversal uses the same bucket and chain order.
    pub fn iter(&self) -> impl Iterator<Item = i64> + '_ {
        let mut cursor = Cursor::new(self);
        std::iter::from_fn(move || cursor.advance(self))
    }

    pub fn remove(&mut self, key: i64) -> HtsResult<bool> {
        self.removeWithHash(key, Self::longHash(key))
    }

    pub fn removeWithHash(&mut self, key: i64, hash: i32) -> HtsResult<bool> {
        if key < 0 {
            return Err(Failure(3, "java.lang.IllegalArgumentException: Tried to remove by negative key in LongHopScotchSet".into()));
        }
        let Some((i, prev)) = self.find(key, hash) else { return Ok(false) };
        self.removeAtIndex(i, prev);
        Ok(true)
    }

    pub fn size(&self) -> i32 {
        self.size
    }

    fn hashToIndex(&self, hash: i32) -> usize {
        hash.rem_euclid(self.buckets.len() as i32) as usize
    }

    fn insert(&mut self, entryValue: i64, hashValue: i32) -> HtsResult<bool> {
        let bucket = self.hashToIndex(hashValue);
        if self.buckets[bucket] != 0 && !self.isChainHead(bucket) {
            self.evict(bucket)?;
        }
        let target = if self.buckets[bucket] == 0 {
            self.status[bucket] = HEAD;
            bucket
        } else {
            let mut end = bucket;
            loop {
                if Self::getValue(self.buckets[end]) == entryValue {
                    return Ok(false);
                }
                let offset = self.getOffset(end);
                if offset == 0 { break; }
                end = self.getIndex(end, offset);
            }
            self.insertIntoChain(bucket, end)?
        };
        self.buckets[target] = entryValue | i64::MIN;
        self.size += 1;
        Ok(true)
    }

    fn removeAtIndex(&mut self, bucket: usize, predecessor: usize) {
        let offset = self.getOffset(bucket);
        if offset == 0 {
            self.buckets[bucket] = 0;
            self.status[bucket] = 0;
            if predecessor != NO_ELEMENT_INDEX {
                self.status[predecessor] &= HEAD;
            }
        } else {
            self.moveTail(bucket, bucket);
        }
        self.size -= 1;
    }

    // Fill a hole in the chain with the last entry, keeping all earlier
    // offsets unchanged. Both removal and eviction use this operation.
    fn moveTail(&mut self, head: usize, hole: usize) -> usize {
        let mut prev = head;
        let mut last = self.getIndex(head, self.getOffset(head));
        while self.getOffset(last) != 0 {
            prev = last;
            last = self.getIndex(last, self.getOffset(last));
        }
        self.buckets[hole] = self.buckets[last];
        self.buckets[last] = 0;
        self.status[last] = 0;
        self.status[prev] &= HEAD;
        last
    }

    fn insertIntoChain(&mut self, bucket: usize, end: usize) -> HtsResult<usize> {
        let toEnd = self.getIndexDiff(bucket, end);
        let mut empty = self.findEmptyBucket(bucket);
        let mut distance = self.getIndexDiff(bucket, empty);
        while distance > toEnd + MAX_HOP {
            empty = self.hopscotch(bucket, empty)?;
            distance = self.getIndexDiff(bucket, empty);
        }
        if distance > toEnd {
            self.status[end] += (distance - toEnd) as u8;
        } else {
            self.linkIntoChain(bucket, empty)?;
        }
        Ok(empty)
    }

    fn linkIntoChain(&mut self, mut i: usize, empty: usize) -> HtsResult<()> {
        let mut remaining = self.getIndexDiff(i, empty);
        loop {
            let offset = self.getOffset(i);
            if offset >= remaining {
                self.status[i] -= (offset - remaining) as u8;
                self.status[empty] = (offset - remaining) as u8;
                return Ok(());
            }
            if offset == 0 {
                // A broken chain cannot reach the target. The corresponding
                // Java loop would advance by zero indefinitely.
                return Err(Failure(69, "LongHopscotchSet: chain ended before the target bucket.".into()));
            }
            i = self.getIndex(i, offset);
            remaining -= offset;
        }
    }

    fn evict(&mut self, evictee: usize) -> HtsResult<()> {
        let bucket = self.hashToIndex(Self::longHash(Self::getValue(self.buckets[evictee])));
        let toEvictee = self.getIndexDiff(bucket, evictee);
        let mut empty = self.findEmptyBucket(bucket);
        let mut from = bucket;
        loop {
            while self.getIndexDiff(bucket, empty) > toEvictee {
                empty = self.hopscotch(from, empty)?;
            }
            if empty == evictee { return Ok(()); }
            from = empty;
            self.linkIntoChain(bucket, empty)?;
            empty = self.moveTail(bucket, empty);
        }
    }

    fn findEmptyBucket(&self, mut bucket: usize) -> usize {
        loop {
            bucket = self.getIndex(bucket, 1);
            if self.buckets[bucket] == 0 { return bucket; }
        }
    }

    fn isChainHead(&self, i: usize) -> bool { self.status[i] & HEAD != 0 }
    fn getOffset(&self, i: usize) -> usize { usize::from(self.status[i] & !HEAD) }

    fn getIndex(&self, i: usize, offset: usize) -> usize {
        let index = i + offset;
        if index >= self.buckets.len() { index - self.buckets.len() } else { index }
    }

    fn getIndexDiff(&self, first: usize, second: usize) -> usize {
        if second < first { self.buckets.len() - first + second } else { second - first }
    }

    fn hopscotch(&mut self, from: usize, empty: usize) -> HtsResult<usize> {
        let distance = self.getIndexDiff(from, empty);
        for back in (2..=MAX_HOP).rev() {
            let bucket = if empty < back { self.buckets.len() + empty - back } else { empty - back };
            let offset = self.getOffset(bucket);
            if offset != 0 && offset < back && back - offset < distance {
                let moved = self.getIndex(bucket, offset);
                self.r#move(bucket, moved, empty);
                return Ok(moved);
            }
        }
        Err(illegalState(format!("Hopscotching failed at load factor {}", self.loadFactor())))
    }

    fn r#move(&mut self, mut prev: usize, moved: usize, empty: usize) {
        let mut distance = self.getIndexDiff(moved, empty);
        let mut next = self.getOffset(moved);
        if next == 0 || next > distance {
            self.status[prev] += distance as u8;
        } else {
            self.status[prev] += next as u8;
            distance -= next;
            prev = self.getIndex(moved, next);
            loop {
                next = self.getOffset(prev);
                if next == 0 || next >= distance { break; }
                distance -= next;
                prev = self.getIndex(prev, next);
            }
            self.status[prev] = distance as u8;
        }
        if next != 0 {
            self.status[empty] = (next - distance) as u8;
        }
        self.buckets[empty] = self.buckets[moved];
        self.buckets[moved] = 0;
        self.status[moved] = 0;
    }

    fn loadFactor(&self) -> String {
        rupicard_jdk::java::lang::double::toString(f64::from(self.size) / self.capacity() as f64)
    }

    fn resize(&mut self, maxCapacity: usize) -> HtsResult<()> {
        let capacity = getLegalSizeAbove(self.capacity(), 1.0)?;
        if capacity > maxCapacity {
            return Err(Failure(69, "Oversized LongHopscotchSet payload.".into()));
        }
        let mut grown = Self::withCapacity(capacity);
        let mut i = 0;
        loop {
            let entry = self.buckets[i];
            if entry != 0 {
                let key = Self::getValue(entry);
                if let Err(e) = grown.insert(key, Self::longHash(key)) {
                    if e.0 == 69 { return Err(e); }
                    return Err(illegalState(format!(
                        "Hopscotching failed at load factor {}, and resizing didn't help.",
                        self.loadFactor()
                    )));
                }
            }
            i = (i + MAX_HOP) % self.buckets.len();
            if i == 0 { break; }
        }
        let oldSize = self.size;
        *self = grown;
        if self.size != oldSize {
            return Err(illegalState("Lost some elements during resizing."));
        }
        Ok(())
    }

    pub fn containsAll(&self, vals: &[i64]) -> bool {
        vals.iter().all(|&key| self.contains(key))
    }

    pub fn addAll(&mut self, entryValues: &[i64]) -> HtsResult<()> {
        for &key in entryValues { self.add(key)?; }
        Ok(())
    }

    pub fn equals(&self, that: &Self) -> bool {
        std::ptr::eq(self, that) ||
            (self.size == that.size && self.iter().all(|key| that.contains(key)))
    }

    pub fn hashCode(&self) -> i32 {
        self.buckets.iter().copied().filter(|&entry| entry != 0).fold(0i32, |sum, entry| {
            let key = Self::getValue(entry);
            sum.wrapping_add((key ^ (key >> 32)) as i32)
        })
    }

    pub fn removeAll(&mut self, vals: &[i64]) -> HtsResult<bool> {
        self.removeValues(vals.iter().copied())
    }

    pub fn removeAllSet(&mut self, collection: &Self) -> HtsResult<bool> {
        self.removeValues(collection.iter())
    }

    fn removeValues(&mut self, vals: impl Iterator<Item = i64>) -> HtsResult<bool> {
        let mut result = false;
        for key in vals { result |= self.remove(key)?; }
        Ok(result)
    }
}

impl PartialEq for LongHopscotchSet {
    fn eq(&self, that: &Self) -> bool { self.equals(that) }
}

impl Eq for LongHopscotchSet {}

struct Cursor {
    bucketHeadIndex: usize,
    currentIndex: usize,
    prevIndex: usize,
    removeIndex: usize,
    removePrevIndex: usize,
}

impl Cursor {
    fn new(set: &LongHopscotchSet) -> Self {
        let mut cursor = Self {
            bucketHeadIndex: NO_ELEMENT_INDEX,
            currentIndex: NO_ELEMENT_INDEX,
            prevIndex: NO_ELEMENT_INDEX,
            removeIndex: NO_ELEMENT_INDEX,
            removePrevIndex: NO_ELEMENT_INDEX,
        };
        cursor.nextBucketHead(set, 0);
        cursor
    }

    fn nextBucketHead(&mut self, set: &LongHopscotchSet, start: usize) {
        for i in start..set.buckets.len() {
            if set.isChainHead(i) {
                self.bucketHeadIndex = i;
                self.currentIndex = i;
                self.prevIndex = NO_ELEMENT_INDEX;
                return;
            }
        }
        self.bucketHeadIndex = NO_ELEMENT_INDEX;
    }

    fn advance(&mut self, set: &LongHopscotchSet) -> Option<i64> {
        if self.bucketHeadIndex == NO_ELEMENT_INDEX {
            return None;
        }
        self.removeIndex = self.currentIndex;
        self.removePrevIndex = self.prevIndex;
        let offset = set.getOffset(self.currentIndex);
        if offset == 0 {
            self.nextBucketHead(set, self.bucketHeadIndex + 1);
        } else {
            self.prevIndex = self.currentIndex;
            self.currentIndex = set.getIndex(self.currentIndex, offset);
        }
        Some(LongHopscotchSet::getValue(set.buckets[self.removeIndex]))
    }
}

struct LongCompleteIterator<'a> {
    cursor: Cursor,
    set: &'a mut LongHopscotchSet,
}

impl LongIterator for LongCompleteIterator<'_> {
    fn hasNext(&mut self) -> bool {
        self.cursor.bucketHeadIndex != NO_ELEMENT_INDEX
    }

    fn next(&mut self) -> HtsResult<i64> {
        self.cursor.advance(self.set).ok_or_else(||
            Failure(3, "java.util.NoSuchElementException: Iterator exhausted.".into()))
    }

    fn remove(&mut self) -> HtsResult<()> {
        let cursor = &mut self.cursor;
        if cursor.removeIndex == NO_ELEMENT_INDEX {
            return Err(illegalState("Remove without next."));
        }
        self.set.removeAtIndex(cursor.removeIndex, cursor.removePrevIndex);
        if self.set.buckets[cursor.removeIndex] != 0 {
            cursor.currentIndex = cursor.removeIndex;
            cursor.prevIndex = cursor.removePrevIndex;
        }
        cursor.removeIndex = NO_ELEMENT_INDEX;
        Ok(())
    }
}
