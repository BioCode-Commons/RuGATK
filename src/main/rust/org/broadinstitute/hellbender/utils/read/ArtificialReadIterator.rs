//! Lazy SAM records for deterministic traversal and query fixtures.
use ruhtsjdk::htsjdk::samtools::{SAMFileHeader, SAMRecord, SAMSequenceRecord, SortOrder};
use std::sync::Arc;

pub struct ArtificialReadIterator {
    header: Arc<SAMFileHeader>,
    contigs: i32,
    per_contig: i32,
    unmapped: i32,
    contig: i32,
    pos: i32,
    remaining: i32,
    generated: i32,
    prepared: bool,
    open: bool,
    pending: Option<SAMRecord>,
}

pub(crate) fn artificial_record(
    header: Arc<SAMFileHeader>,
    name: &str,
    index: i32,
    start: i32,
    len: usize,
) -> Result<SAMRecord, String> {
    if (index == -1) != (start == 0) {
        return Err(format!(
            "Invalid alignment start for artificial read, start = {start}"
        ));
    }
    let mut read = SAMRecord::new(header);
    read.setReadName(name);
    read.setReferenceIndex(index).map_err(|e| e.to_string())?;
    read.setAlignmentStart(start);
    read.setCigarString(format!("{len}M").as_str());
    read.setReadBases(vec![b'A'; len]);
    read.setBaseQualities(vec![b'A'; len]);
    read.setReadUnmappedFlag(index == -1);
    Ok(read)
}

impl ArtificialReadIterator {
    pub fn new(
        first: i32,
        last: i32,
        per_contig: i32,
        unmapped: i32,
        header: Arc<SAMFileHeader>,
    ) -> Result<Self, String> {
        let contigs = last
            .checked_sub(first)
            .and_then(|x| x.checked_add(1))
            .ok_or("contig range overflow")?;
        if contigs < 0
            || contigs > header.getSequenceDictionary().size()
            || per_contig < 0
            || per_contig == i32::MAX
            || unmapped < 0
        {
            return Err("Invalid artificial read counts or sequence dictionary".into());
        }
        Ok(Self {
            header,
            contigs,
            per_contig,
            unmapped,
            contig: 0,
            pos: 1,
            remaining: unmapped,
            generated: 0,
            prepared: false,
            open: false,
            pending: None,
        })
    }
    pub fn from_range(
        first: i32,
        last: i32,
        per_contig: i32,
        unmapped: i32,
    ) -> Result<Self, String> {
        let mut header = SAMFileHeader::new();
        header.setSortOrder(SortOrder::coordinate);
        let size = per_contig.checked_add(50).ok_or("contig length overflow")?;
        for id in first..=last {
            header.addSequence(
                SAMSequenceRecord::new(&id.to_string(), size).map_err(|e| e.to_string())?,
            )?;
        }
        Self::new(first, last, per_contig, unmapped, Arc::new(header))
    }
    pub fn header(&self) -> &SAMFileHeader {
        &self.header
    }
    pub fn peek(&self) -> Option<&SAMRecord> {
        self.pending.as_ref()
    }
    /// Includes a prefetched record, as does the upstream readsTaken method.
    pub fn reads_taken(&self) -> i32 {
        self.generated
    }
    pub fn close(&mut self) {
        self.open = false;
    }
    pub fn is_open(&self) -> bool {
        self.open
    }
    pub fn reset(&mut self) {
        self.contig = 0;
        self.pos = 1;
        self.generated = 0;
        self.remaining = self.unmapped;
        self.prepared = false;
        self.pending = None;
    }
    fn advance(&mut self) {
        if self.pos > self.per_contig {
            self.contig = self.contig.saturating_add(1);
            self.pos = 1;
        }
        let (index, start) = if self.contig >= self.contigs {
            if self.remaining == 0 {
                self.pending = None;
                return;
            }
            self.remaining -= 1;
            (-1, 0)
        } else {
            let p = self.pos;
            self.pos += 1;
            (self.contig, p)
        };
        self.generated = self.generated.wrapping_add(1);
        self.pending = Some(
            artificial_record(
                self.header.clone(),
                &self.generated.to_string(),
                index,
                start,
                50,
            )
            .expect("validated sequence index"),
        );
    }
    pub fn has_next(&mut self) -> bool {
        self.open = true;
        if !self.prepared {
            self.prepared = true;
            self.advance();
        }
        self.pending.is_some()
    }
}
impl Iterator for ArtificialReadIterator {
    type Item = SAMRecord;
    fn next(&mut self) -> Option<Self::Item> {
        if !self.has_next() {
            return None;
        }
        let current = self.pending.take();
        self.advance();
        current
    }
}
