//! Rolling reference windows for STR units spanning interval and cache boundaries.
#![allow(non_snake_case)]
use crate::{failure::HtsResult, reference_context_native::ReferenceContext};
pub(crate) struct BufferedReferenceBases<'a> {
    source: &'a mut ReferenceContext,
    contig: &'a str,
    pub(crate) length: i64,
    size: i64,
    start: i64,
    buffer: Vec<u8>,
    previousBuffer: Vec<u8>,
}
impl<'a> BufferedReferenceBases<'a> {
    pub(crate) fn of(
        source: &'a mut ReferenceContext,
        contig: &'a str,
        length: i32,
        size: i32,
    ) -> Self {
        Self {
            source,
            contig,
            length: i64::from(length),
            size: i64::from(size.min(length)),
            start: -1,
            buffer: Vec::new(),
            previousBuffer: Vec::new(),
        }
    }
    fn loadStartingAt(&mut self, location: i64) -> HtsResult<()> {
        let end = (location + self.size - 1).min(self.length);
        let contiguous = self.start + self.buffer.len() as i64 == location;
        std::mem::swap(&mut self.buffer, &mut self.previousBuffer);
        if !contiguous {
            self.previousBuffer.clear();
        }
        self.buffer.clear();
        let bases = self
            .source
            .getBases(self.contig, location as i32, end as i32)?;
        if bases.len() as i64 != end - location + 1 {
            return Err("Truncated STR reference window".into());
        }
        self.buffer.extend_from_slice(&bases);
        self.start = location;
        Ok(())
    }
    #[inline]
    pub(crate) fn byteAt(&mut self, location: i64) -> HtsResult<u8> {
        let offset = location - self.start;
        if let Some(&base) = self.buffer.get(offset as usize) {
            return Ok(base);
        }
        if offset < 0 {
            let prev = offset + self.previousBuffer.len() as i64;
            if let Some(&base) = self.previousBuffer.get(prev as usize) {
                return Ok(base);
            }
        }
        if !(1..=self.length).contains(&location) {
            return Err("invalid location".into());
        }
        self.loadStartingAt(location)?;
        Ok(self.buffer[0])
    }
    pub(crate) fn copyBytesAt(&mut self, pos: i64, dest: &mut [u8]) -> HtsResult<usize> {
        let n = dest.len().min((self.length - pos + 1) as usize);
        for (i, slot) in dest[..n].iter_mut().enumerate() {
            *slot = self.byteAt(pos + i as i64)?;
        }
        Ok(n)
    }
}
