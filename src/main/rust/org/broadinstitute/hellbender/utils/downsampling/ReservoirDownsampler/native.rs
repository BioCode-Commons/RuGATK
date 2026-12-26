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
        Self { targetSampleSize, totalReadsSeen: 0, items: Vec::new() }
    }

    pub(crate) fn submit(&mut self, read: R, random: &mut Random) -> HtsResult<()> {
        self.totalReadsSeen = self.totalReadsSeen.wrapping_add(1);
        if self.totalReadsSeen <= self.targetSampleSize {
            self.items.push(read);
        } else {
            let slot = random.nextIntBounded(self.totalReadsSeen)
                .map_err(|e| Failure(3, e.to_string()))?;
            if slot < self.targetSampleSize {
                self.items[slot as usize] = read;
            }
        }
        Ok(())
    }

    pub(crate) fn consumeFinalizedItems(&mut self) -> std::vec::Drain<'_, R> {
        self.totalReadsSeen = 0;
        self.items.drain(..)
    }
}
