//! ReadsWithSameUMI.java. Store one ordered molecule and its inclusive span.
#![allow(non_snake_case)]
use crate::{
    failure::{Failure, HtsResult},
    molecule_id::MoleculeID,
    queryname_sam::{exception, sam_error},
    read_walker_native::mapped,
    simple_interval::SimpleInterval,
};
use ruhtsjdk::htsjdk::samtools::SAMRecord;

pub(crate) const FGBIO_MI_TAG_DELIMITER: char = '/';

pub(crate) struct ReadsWithSameUMI {
    pub(crate) moleculeID: MoleculeID,
    interval: SimpleInterval,
    reads: Vec<SAMRecord>,
    strandCounts: Option<(usize, usize)>,
}

impl ReadsWithSameUMI {
    pub(crate) fn new(read: SAMRecord) -> HtsResult<Self> {
        let moleculeID = MoleculeID::new(&read)?;
        Self::init(read, moleculeID)
    }

    pub(crate) fn init(read: SAMRecord, moleculeID: MoleculeID) -> HtsResult<Self> {
        // GATKRead exposes an unmapped record as (null, 0, 0), even if
        // the SAMRecord stores the mate's alignment coordinates.
        let interval = if mapped(&read) {
            SimpleInterval::new(
                Some(read.getReferenceName()), read.getAlignmentStart(),
                read.getAlignmentEnd().map_err(sam_error)?,
            )
        } else {
            SimpleInterval::new(None, 0, 0)
        }.map_err(|e| Failure(3, e.to_string()))?;
        let strandCounts = Some(MoleculeID::strandCounts(moleculeID.getStrand()));
        let mut reads = Vec::with_capacity(2);
        reads.push(read);
        Ok(Self { moleculeID, interval, reads, strandCounts })
    }

    pub(crate) fn getReads(&self) -> &[SAMRecord] {
        &self.reads
    }

    pub(crate) fn countStrands(&self) -> HtsResult<(usize, usize)> {
        // A missing strand on a later read fails only when rejectSet runs.
        // Resolve that exception via the original list operation; valid
        // duplex families use the counts accumulated while reading MI.
        match self.strandCounts {
            Some(counts) => Ok(counts),
            None => MoleculeID::countStrands(self.getReads()),
        }
    }

    pub(crate) fn intoReads(self) -> Vec<SAMRecord> {
        self.reads
    }

    pub(crate) fn isEmpty(&self) -> bool {
        self.reads.is_empty()
    }

    pub(crate) fn getMoleculeNumber(&self) -> i32 {
        self.moleculeID.getMoleculeNumber()
    }

    pub(crate) fn getInterval(&self) -> &SimpleInterval {
        &self.interval
    }

    pub(crate) fn getContig(&self) -> &str {
        self.getInterval().getContig()
    }

    pub(crate) fn getStart(&self) -> i32 {
        self.getInterval().getStart()
    }

    pub(crate) fn getEnd(&self) -> i32 {
        self.getInterval().getEnd()
    }

    pub(crate) fn addRead(&mut self, read: SAMRecord) -> HtsResult<()> {
        let tag = MoleculeID::tag(&read)?;
        let (number, strand) = MoleculeID::splitTag(&tag)?;
        let counts = strand.map(MoleculeID::strandCounts);
        self.addReadWithCounts(read, number, counts)
    }

    pub(crate) fn addReadWithCounts(
        &mut self,
        read: SAMRecord,
        number: i32,
        counts: Option<(usize, usize)>,
    ) -> HtsResult<()> {
        if self.getMoleculeNumber() != number {
            return Err(exception("java.lang.IllegalStateException", format!(
                "Molecule number of the set and that of the new read don't match: set number = {}, read number = {number}",
                self.getMoleculeNumber())));
        }
        let contig = mapped(&read).then(|| read.getReferenceName());
        if Some(self.getContig()) != contig {
            return Err(exception("java.lang.IllegalStateException", format!(
                "Adding a read from another contig: set contig = {}, read contig = {}",
                self.getContig(), contig.unwrap_or("null"))));
        }
        let start = self.getStart().min(read.getAlignmentStart());
        let end = self.getEnd().max(read.getAlignmentEnd().map_err(sam_error)?);
        if start != self.getStart() || end != self.getEnd() {
            self.interval = SimpleInterval::new(contig, start, end)
                .map_err(|e| Failure(3, e.to_string()))?;
        }
        self.strandCounts = self.strandCounts.zip(counts)
            .map(|((a, b), (da, db))| (a + da, b + db));
        self.reads.push(read);
        Ok(())
    }
}
