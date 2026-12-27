//! Repeat context of reference offsets covered by HC events.
#![allow(non_snake_case)]
use crate::failure::{Failure, HtsResult};

pub struct DragstrReferenceAnalyzer<'a> {
    bases: &'a [u8],
    start: i32,
    end: i32,
    period: Vec<i32>,
    forwardRepeats: Vec<i32>,
}
impl<'a> DragstrReferenceAnalyzer<'a> {
    pub fn of(bases: &'a [u8], start: i32, end: i32, maxPeriod: i32) -> HtsResult<Self> {
        if end < start || start < 0 || end as usize > bases.len() {
            return Err(Failure(
                3,
                format!(
                    "java.lang.IndexOutOfBoundsException: bad indexes {start} {end} {}",
                    bases.len()
                ),
            ));
        }
        let mut result = Self {
            bases,
            start,
            end,
            period: vec![1; (end - start) as usize],
            forwardRepeats: vec![0; (end - start) as usize],
        };
        if start == end {
            return Ok(result);
        }
        let start = start as usize;
        let end = end as usize;
        result.processPeriodOne(start, end);
        for period in 2..=maxPeriod {
            let p = period as usize;
            if bases.len() < 2 * p {
                break;
            }
            let margin = (end + p).min(bases.len()) - 1;
            let right = margin - p;
            if right < start {
                continue;
            }
            // Count complete units beyond the rightmost start. Keep any partial
            // match when extending back into the event interval.
            let mut remaining = p;
            let mut carry = 1;
            for i in margin..bases.len() {
                if bases[i - p] != bases[i] {
                    break;
                }
                remaining -= 1;
                if remaining == 0 {
                    carry += 1;
                    remaining = p
                }
            }
            result.update(right - start, period, carry);
            for i in (start..right).rev() {
                if bases[i] != bases[i + p] {
                    carry = 1;
                    remaining = p;
                    continue;
                }
                remaining -= 1;
                if remaining == 0 {
                    carry += 1;
                    remaining = p
                }
                result.update(i - start, period, carry);
            }
        }
        Ok(result)
    }
    fn update(&mut self, offset: usize, period: i32, count: i32) {
        // Ties keep the shorter period.
        if count > self.forwardRepeats[offset] {
            self.forwardRepeats[offset] = count;
            self.period[offset] = period
        }
    }
    fn processPeriodOne(&mut self, start: usize, end: usize) {
        let mut last = self.bases[end - 1];
        let mut carry = self.bases[end..].iter().take_while(|&&b| b == last).count() as i32;
        for i in (start..end).rev() {
            let next = self.bases[i];
            carry = if last == next { carry + 1 } else { 1 };
            self.forwardRepeats[i - start] = carry;
            last = next;
        }
    }
    fn lookup(&self, position: i32, array: &[i32]) -> HtsResult<i32> {
        let offset = position.wrapping_sub(self.start);
        if offset < 0 || position > self.end {
            return Err(Failure(
                3,
                format!("java.lang.IllegalArgumentException: postion {position} is outside bounds"),
            ));
        }
        let i = offset as usize;
        array.get(i).copied().ok_or_else(|| Failure(3,format!("java.lang.ArrayIndexOutOfBoundsException: Index {i} out of bounds for length {}",array.len())))
    }
    pub fn period(&self, position: i32) -> HtsResult<i32> {
        self.lookup(position, &self.period)
    }
    pub fn repeatUnit(&self, position: i32) -> HtsResult<&'a [u8]> {
        let period = self.period(position)?;
        Ok(&self.bases[position as usize..(position + period) as usize])
    }
    pub fn repeatUnitAsString(&self, position: i32) -> HtsResult<String> {
        Ok(String::from_utf8_lossy(self.repeatUnit(position)?).into_owned())
    }
    pub fn repeatLength(&self, position: i32) -> HtsResult<i32> {
        let mut result = self.lookup(position, &self.forwardRepeats)?;
        let p = self.period[(position - self.start) as usize] as usize;
        let mut remaining = p;
        for i in (0..position as usize).rev() {
            if self.bases[i] != self.bases[i + p] {
                break;
            }
            remaining -= 1;
            if remaining == 0 {
                remaining = p;
                result += 1
            }
        }
        Ok(result)
    }
}
