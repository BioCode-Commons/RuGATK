//! Dictionary-relative coordinates, using GATK's one-based absolute positions.
#![allow(non_snake_case)]
use crate::{failure::{Failure, HtsResult}, simple_interval::SimpleInterval};
use ruhtsjdk::htsjdk::samtools::SAMSequenceDictionary;

pub struct AbsoluteCoordinates<'a> {
    dictionary: &'a SAMSequenceDictionary,
    lengths: Vec<i32>,
    percentiles: Vec<usize>,
    accumulative: Vec<i64>,
    total: i64,
    percentileFactor: f32,
    lastCtg: usize,
}

#[derive(Clone, Copy, Debug, Eq, PartialEq)]
pub struct Relative<'a> {
    pub contig: &'a str,
    pub contigIndex: i32,
    pub position: i32,
}

fn invalid(message: &str) -> Failure {
    Failure(3, format!("java.lang.IllegalArgumentException: {message}"))
}

fn indexError(index: i32, length: usize) -> Failure {
    Failure(3, format!(
        "java.lang.ArrayIndexOutOfBoundsException: Index {index} out of bounds for length {length}"
    ))
}

impl<'a> AbsoluteCoordinates<'a> {
    pub fn of(dictionary: &'a SAMSequenceDictionary) -> HtsResult<Self> {
        let lengths = dictionary.getSequences().iter()
            .map(|seq| seq.getSequenceLength()).collect::<Vec<_>>();
        if lengths.is_empty() {
            return Err(indexError(0, 0));
        }
        let mut total = 0_i64;
        let mut accumulative = Vec::with_capacity(lengths.len() + 1);
        for &length in &lengths {
            accumulative.push(total);
            total += i64::from(length);
        }
        accumulative.push(total);
        let percentiles = Self::calculatePercentiles(&lengths, &accumulative, total);
        let percentileFactor = (percentiles.len() - 1) as f32 / total as f32;
        Ok(Self {
            dictionary, lengths, percentiles, accumulative, total, percentileFactor, lastCtg: 0,
        })
    }

    fn calculatePercentiles(lengths: &[i32], accumulative: &[i64], total: i64) -> Vec<usize> {
        let n = 2 * accumulative.len();
        let mut result = vec![0; n + 1];
        // The Java division rounds to float before widening to double.
        let fraction = f64::from(total as f32 / n as f32);
        let mut fractionAccumulator = 0.0_f64;
        let mut j = 0;
        for (i, &end) in accumulative.iter().skip(1).enumerate() {
            while fractionAccumulator < end as f64 && j < n {
                result[j] = i;
                j += 1;
                fractionAccumulator += fraction;
            }
        }
        result[n] = lengths.len() - 1;
        result
    }

    pub fn toAbsolute(&mut self, ctgName: &str, position: i32) -> HtsResult<i64> {
        self.toAbsoluteIndex(self.dictionary.getSequenceIndex(ctgName), position)
    }

    pub fn toAbsoluteInterval(&mut self, interval: &SimpleInterval) -> HtsResult<i64> {
        self.toAbsolute(interval.getContig(), interval.getStart())
    }

    pub fn toAbsoluteIndex(&mut self, ctgIdx: i32, position: i32) -> HtsResult<i64> {
        let i = ctgIdx as usize;
        let length = *self.lengths.get(i).ok_or_else(|| indexError(ctgIdx, self.lengths.len()))?;
        // GATK only checks the upper bound in the relative-to-absolute direction.
        if length < position {
            return Err(invalid("position outside containg contig"));
        }
        self.lastCtg = i;
        Ok(self.accumulative[i] + i64::from(position))
    }

    pub fn toSimpleInterval(&mut self, absoluteStart: i64, length: i32) -> HtsResult<SimpleInterval> {
        let r = self.toRelative(absoluteStart)?;
        let end = r.position.wrapping_add(length).wrapping_sub(1);
        SimpleInterval::new(Some(r.contig), r.position, end)
            .map_err(|e| Failure(3, e.to_string()))
    }

    pub fn toRelative(&mut self, absolute: i64) -> HtsResult<Relative<'a>> {
        if absolute < 1 {
            return Err(invalid("absolute cannot be less than 1"));
        }
        if absolute > self.total {
            return Err(invalid("absolute is too large"));
        }
        let cached = self.lastCtg;
        if !(self.accumulative[cached] < absolute && absolute <= self.accumulative[cached + 1]) {
            self.lastCtg = self.searchRelative(absolute)?;
        }
        let contigIndex = self.lastCtg as i32;
        let contig = self.dictionary.getSequenceByIndex(contigIndex)
            .and_then(|s| s.getSequenceName())
            .ok_or_else(|| indexError(contigIndex, self.lengths.len()))?;
        Ok(Relative {
            contig,
            contigIndex,
            position: (absolute - self.accumulative[self.lastCtg]) as i32,
        })
    }

    fn searchRelative(&self, target: i64) -> HtsResult<usize> {
        let percentileIndex = (target as f32 * self.percentileFactor) as usize;
        let Some(mut i) = self.percentiles.get(percentileIndex).copied() else {
            return Err(invalid(&format!("xx {target} {}", self.total)));
        };
        let mut j = self.percentiles.get(percentileIndex + 1)
            .copied().unwrap_or(self.lengths.len() - 1);
        while i < j {
            let mid = (i + j) / 2;
            if self.accumulative[mid] >= target {
                j = mid - 1;
            } else if self.accumulative[mid + 1] < target {
                i = mid + 1;
            } else {
                return Ok(mid);
            }
        }
        Ok(i)
    }
}
