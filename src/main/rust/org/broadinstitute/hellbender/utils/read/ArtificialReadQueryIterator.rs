//! Match the seek and endpoint rules of the upstream artificial query iterator.
use crate::artificial_read_iterator::ArtificialReadIterator;
use ruhtsjdk::htsjdk::samtools::{SAMFileHeader, SAMRecord};

pub struct ArtificialReadQueryIterator {
    reads: ArtificialReadIterator,
    interval: Option<(i32, i32, i32)>,
    overlapping: bool,
    seeked: bool,
}
impl ArtificialReadQueryIterator {
    pub fn new(reads: ArtificialReadIterator) -> Self {
        Self {
            reads,
            interval: None,
            overlapping: false,
            seeked: false,
        }
    }
    pub fn header(&self) -> &SAMFileHeader {
        self.reads.header()
    }
    pub fn peek(&self) -> Option<&SAMRecord> {
        self.reads.peek()
    }
    pub fn reads_taken(&self) -> i32 {
        self.reads.reads_taken()
    }
    pub fn close(&mut self) {
        self.reads.close()
    }
    pub fn reset(&mut self) {
        self.interval = None;
        self.seeked = false;
        self.reads.reset()
    }
    pub fn ensure_untouched(&self) -> Result<(), String> {
        if self.reads.is_open() {
            Err("We've already been used as an iterator; you can't query after that".into())
        } else {
            Ok(())
        }
    }
    pub fn query_contained(&mut self, contig: &str, start: i32, stop: i32) -> Result<(), String> {
        self.query(contig, start, stop, true)
    }
    pub fn query_overlapping(&mut self, contig: &str, start: i32, stop: i32) -> Result<(), String> {
        self.query(contig, start, stop, false)
    }
    pub fn query(
        &mut self,
        contig: &str,
        start: i32,
        stop: i32,
        contained: bool,
    ) -> Result<(), String> {
        self.ensure_untouched()?;
        self.reset();
        self.overlapping = !contained;
        let index = self.header().getSequenceIndex(contig);
        if index < 0 {
            return Err(format!("ArtificialContig{contig} doesn't exist"));
        }
        self.interval = Some((index, start, if stop < 0 { i32::MAX } else { stop }));
        while self.reads.has_next()
            && self
                .peek()
                .unwrap()
                .getReferenceIndex()
                .map_err(|e| e.to_string())?
                < index
        {
            self.reads.next();
        }
        if !self.reads.has_next() {
            return Err("Unable to find the target chromosome".into());
        }
        // GATK seeks to a start position even for the overlapping query.
        while self.reads.has_next() && self.peek().unwrap().getAlignmentStart() < start {
            self.reads.next();
        }
        if !self.peek().is_some_and(|r| self.matches(r)) {
            return Err("The next read doesn't match".into());
        }
        self.seeked = true;
        Ok(())
    }
    pub fn matches(&self, read: &SAMRecord) -> bool {
        let (index, start, stop) = self.interval.unwrap_or((-1, 0, 0));
        if read.getReferenceIndex().ok() != Some(index) {
            return false;
        }
        if index < 0 {
            return true;
        }
        let a = read.getAlignmentStart();
        let Ok(b) = read.getAlignmentEnd() else {
            return false;
        };
        if self.overlapping {
            (start..=stop).contains(&a) || (start..=stop).contains(&b)
        } else {
            a >= start && b <= stop
        }
    }
    pub fn has_next(&mut self) -> bool {
        self.reads.has_next() && (!self.seeked || self.peek().is_some_and(|r| self.matches(r)))
    }
}
impl Iterator for ArtificialReadQueryIterator {
    type Item = SAMRecord;
    fn next(&mut self) -> Option<Self::Item> {
        if self.has_next() {
            self.reads.next()
        } else {
            None
        }
    }
}
#[cfg(test)]
mod tests {
    use super::*;
    #[test]
    fn artificial_prefetch_and_unmapped_tail() {
        let mut it = ArtificialReadIterator::from_range(7, 8, 2, 2).unwrap();
        assert!(it.peek().is_none());
        assert!(it.has_next() && it.has_next());
        assert_eq!(it.reads_taken(), 1);
        assert_eq!(it.peek().unwrap().getReadName(), Some("1"));
        let v: Vec<_> = it.by_ref().collect();
        assert_eq!(it.reads_taken(), 6);
        assert_eq!(v.len(), 6);
        for (i, r) in v.iter().enumerate() {
            assert_eq!(r.getReferenceIndex().unwrap(), [0, 0, 1, 1, -1, -1][i]);
            assert_eq!(r.getAlignmentStart(), [1, 2, 1, 2, 0, 0][i]);
            assert_eq!(r.getReadUnmappedFlag(), i >= 4);
            assert_eq!(r.getReadLength(), 50);
        }
        assert!(it.next().is_none());
        it.reset();
        assert_eq!(it.count(), 6);
    }
    #[test]
    fn artificial_query_seek_and_reopen() {
        let mut it = ArtificialReadQueryIterator::new(
            ArtificialReadIterator::from_range(7, 8, 120, 2).unwrap(),
        );
        assert!(it.query_contained("9", 1, 50).is_err());
        it.query_contained("8", 4, 55).unwrap();
        assert_eq!(it.reads_taken(), 124);
        assert_eq!(it.by_ref().count(), 3);
        assert!(it.query_contained("7", 1, 60).is_err());
        it.close();
        it.query_overlapping("7", 4, 7).unwrap();
        assert_eq!(
            it.by_ref()
                .map(|r| r.getAlignmentStart())
                .collect::<Vec<_>>(),
            vec![4, 5, 6, 7]
        );
        it.close();
        it.query_contained("8", 119, -1).unwrap();
        assert_eq!(it.by_ref().count(), 2);
        it.close();
        assert!(it.query_contained("7", 1, 49).is_err());
    }
}
