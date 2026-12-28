//! Local partition operations on immutable SAM records. Source blocks must be
//! supplied in traversal order. For a recorded Spark shuffle, the reducer
//! partitions themselves can be supplied to preserve their exact fetch order.
#![allow(non_snake_case)]

use crate::{
    command_line_program_native::warnEnabled,
    failure::{Failure, HtsResult},
};
use ruhtsjdk::htsjdk::samtools::SAMRecord;
use rupicard_jdk::java::{lang::object::JavaHash, util::hash_map::BorrowedStringValueMap};
use std::{
    cell::{Cell, RefCell},
    rc::Rc,
};

type ReadList<'a> = Vec<&'a SAMRecord>;
pub type ReadPartitions<'a> = Rc<[Vec<&'a SAMRecord>]>;
type Split<'a> = (ReadPartitions<'a>, ReadPartitions<'a>);

pub struct PSPairedUnpairedSplitterSpark<'a> {
    reads: &'a [Vec<SAMRecord>],
    readsPerPartitionGuess: i32,
    shouldBeCached: bool,
    isCached: Cell<bool>,
    repartitionedReads: RefCell<Option<Split<'a>>>,
}

/// Like flatMap, constructing a view does not start a traversal.
pub struct ReadView<'s, 'a> {
    splitter: &'s PSPairedUnpairedSplitterSpark<'a>,
    paired: bool,
}

impl<'a> ReadView<'_, 'a> {
    pub fn partitions(&self) -> HtsResult<ReadPartitions<'a>> {
        let (paired, unpaired) = self.splitter.materialize()?;
        Ok(if self.paired { paired } else { unpaired })
    }

    pub fn collect(&self) -> HtsResult<Vec<&'a SAMRecord>> {
        let partitions = self.partitions()?;
        let mut reads = Vec::with_capacity(partitions.iter().map(Vec::len).sum());
        for partition in partitions.iter() {
            reads.extend_from_slice(partition);
        }
        Ok(reads)
    }
}

impl<'a> PSPairedUnpairedSplitterSpark<'a> {
    pub fn new(
        reads: &'a [Vec<SAMRecord>],
        readsPerPartitionGuess: i32,
        cacheReads: bool,
    ) -> Self {
        Self {
            reads,
            readsPerPartitionGuess,
            shouldBeCached: cacheReads,
            isCached: Cell::new(cacheReads),
            repartitionedReads: RefCell::new(None),
        }
    }

    fn repartitionReadsByName(&self) -> Vec<ReadList<'a>> {
        // Spark HashPartitioner uses the original Java String hash and
        // nonNegativeMod. HashMap's spread hash applies only inside a bucket.
        let count = self.reads.len();
        let mut partitions = vec![Vec::new(); count];
        for read in self.reads.iter().flatten() {
            let hash = read.getReadName().java_hash();
            let partition = i64::from(hash).rem_euclid(count as i64) as usize;
            partitions[partition].push(read);
        }
        partitions
    }

    fn mapPartitionsToPairedAndUnpairedLists(
        iter: impl ExactSizeIterator<Item = &'a SAMRecord>,
        readsPerPartitionGuess: i32,
    ) -> HtsResult<(ReadList<'a>, ReadList<'a>)> {
        // ArrayList is constructed before HashMap, even in an empty partition.
        let guess = usize::try_from(readsPerPartitionGuess).map_err(|_| {
            Failure(
                3,
                format!("java.lang.IllegalArgumentException: Illegal Capacity: {readsPerPartitionGuess}"),
            )
        })?;
        let mut paired = Vec::with_capacity(guess.min(iter.len()));
        let mut unpaired = BorrowedStringValueMap::withCapacity(readsPerPartitionGuess)
            .map_err(|e| Failure(3, format!("{}: {}", e.class_name(), e.message())))?;
        for read in iter {
            let name = read.getReadName();
            // The values are never null, so remove also tests membership.
            // A third occurrence of the same name starts a fresh pair.
            if let Some(previous) = unpaired.removeOrPut(name, read) {
                paired.push(read);
                paired.push(previous);
            }
        }
        let remaining = unpaired.values().copied().collect();
        paired.shrink_to_fit();
        Ok((paired, remaining))
    }

    fn materialize(&self) -> HtsResult<Split<'a>> {
        if let Some(split) = self.repartitionedReads.borrow().as_ref() {
            return Ok(split.clone());
        }
        let mut paired = Vec::with_capacity(self.reads.len());
        let mut unpaired = Vec::with_capacity(self.reads.len());
        if let [partition] = self.reads {
            let (p, u) = Self::mapPartitionsToPairedAndUnpairedLists(
                partition.iter(),
                self.readsPerPartitionGuess,
            )?;
            paired.push(p);
            unpaired.push(u);
        } else {
            for partition in self.repartitionReadsByName() {
                let (p, u) = Self::mapPartitionsToPairedAndUnpairedLists(
                    partition.into_iter(),
                    self.readsPerPartitionGuess,
                )?;
                paired.push(p);
                unpaired.push(u);
            }
        }
        let split: Split<'a> = (paired.into(), unpaired.into());
        if self.isCached.get() {
            self.repartitionedReads.replace(Some(split.clone()));
        }
        Ok(split)
    }

    pub fn getPairedReads(&self) -> ReadView<'_, 'a> {
        if self.shouldBeCached && !self.isCached.get() && warnEnabled() {
            eprintln!("WARN  PSPairedUnpairedSplitterSpark - Getting paired reads after call to close(). Performance may be reduced.");
        }
        ReadView { splitter: self, paired: true }
    }

    pub fn getUnpairedReads(&self) -> ReadView<'_, 'a> {
        if self.shouldBeCached && !self.isCached.get() && warnEnabled() {
            eprintln!("WARN  PSPairedUnpairedSplitterSpark - Getting unpaired reads after call to close(). Performance may be reduced.");
        }
        ReadView { splitter: self, paired: false }
    }

    pub fn close(&self) {
        if self.isCached.replace(false) {
            self.repartitionedReads.take();
        }
    }
}
