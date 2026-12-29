//! ReservoirDownsampler.submit() with the invocation's original JDK stream.
#![allow(non_snake_case)]
use crate::failure::{Failure, HtsResult};
use rupicard_jdk::java::util::random::Random;

pub(crate) struct ReservoirDownsampler<R> {
    targetSampleSize: i32,
    totalReadsSeen: i32,
    items: Vec<R>,
}

impl<R> ReservoirDownsampler<R> {
    pub(crate) fn new(targetSampleSize: i32) -> Self {
        Self {
            targetSampleSize,
            totalReadsSeen: 0,
            items: Vec::new(),
        }
    }

    pub(crate) fn submit(&mut self, read: R, random: &mut Random) -> HtsResult<()> {
        self.submitWithReplacement(read, |_, bound| {
            random
                .nextIntBounded(bound)
                .map_err(|e| Failure(3, e.to_string()))
        })
        .map(|_| ())
    }

    /// Selection is deliberately lazy: draws (and name hashing in the
    /// deterministic mode) occur only after the reservoir has filled.
    pub(crate) fn submitWithReplacement(
        &mut self,
        read: R,
        pick: impl FnOnce(&R, i32) -> HtsResult<i32>,
    ) -> HtsResult<Option<(i32, i32)>> {
        self.totalReadsSeen = self.totalReadsSeen.wrapping_add(1);
        if self.totalReadsSeen <= self.targetSampleSize {
            self.items.push(read);
            return Ok(None);
        }
        let slot = pick(&read, self.totalReadsSeen)?;
        if slot < self.targetSampleSize {
            // abs(Integer.MIN_VALUE) remains negative in Java.
            if slot < 0 {
                return Err(Failure(3,format!("java.lang.IndexOutOfBoundsException: Index {slot} out of bounds for length {}",self.items.len())));
            }
            self.items[slot as usize] = read;
        }
        Ok(Some((self.totalReadsSeen, slot)))
    }
    pub(crate) fn peekPending(&self) -> Option<&R> {
        self.items.first()
    }
    pub(crate) fn size(&self) -> usize {
        self.items.len()
    }

    pub(crate) fn consumeFinalizedItems(&mut self) -> std::vec::Drain<'_, R> {
        self.totalReadsSeen = 0;
        self.items.drain(..)
    }
}
