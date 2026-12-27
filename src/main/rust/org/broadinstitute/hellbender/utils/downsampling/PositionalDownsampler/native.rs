//! PositionalDownsampler's default (random replacement) path. The random
//! generator is owned by the invocation, so a change of shard never reseeds it.
#![allow(non_snake_case)]
use crate::{
    failure::{Failure, HtsResult},
    read_walker_native::mapped,
    reservoir_downsampler_native::ReservoirDownsampler,
};
use ruhtsjdk::htsjdk::samtools::{SAMFileHeader, SAMRecord};
use rupicard_jdk::java::util::random::Random;
use std::collections::VecDeque;
pub struct PositionalDownsampler<'a> {
    header: &'a SAMFileHeader,
    random: &'a mut Random,
    reservoir: ReservoirDownsampler<&'a SAMRecord>,
    previousRead: Option<&'a SAMRecord>,
    finalizedReads: VecDeque<&'a SAMRecord>,
}
fn readHasNoAssignedPosition(r: &SAMRecord) -> bool {
    r.getReferenceName() == "*" || r.getAlignmentStart() == 0
}
fn sam_error(e: impl std::fmt::Display) -> Failure {
    Failure(3, e.to_string())
}
pub(crate) fn commonToString(read: &SAMRecord) -> HtsResult<String> {
    let name = read.getReadName().unwrap_or("null");
    if !mapped(read)
        || read
            .getCigar()
            .map_err(sam_error)?
            .getCigarElements()
            .is_empty()
    {
        return Ok(format!("{name} UNMAPPED"));
    }
    Ok(format!(
        "{name} {}:{}-{}",
        read.getReferenceName(),
        read.getAlignmentStart(),
        read.getAlignmentEnd().map_err(sam_error)?
    ))
}
impl<'a> PositionalDownsampler<'a> {
    pub fn new(
        targetCoverage: i32,
        header: &'a SAMFileHeader,
        random: &'a mut Random,
    ) -> HtsResult<Self> {
        if targetCoverage <= 0 {
            return Err(Failure(
                3,
                "java.lang.IllegalArgumentException: targetCoverage must be > 0".into(),
            ));
        }
        Ok(Self {
            header,
            random,
            reservoir: ReservoirDownsampler::new(targetCoverage),
            previousRead: None,
            finalizedReads: VecDeque::new(),
        })
    }
    pub fn submit(&mut self, newRead: &'a SAMRecord) -> HtsResult<()> {
        self.handlePositionalChange(newRead)?;
        if readHasNoAssignedPosition(newRead) {
            self.finalizedReads.push_back(newRead)
        } else {
            self.reservoir.submit(newRead, self.random)?;
        }
        self.previousRead = Some(newRead);
        Ok(())
    }
    fn handlePositionalChange(&mut self, newRead: &SAMRecord) -> HtsResult<()> {
        if let Some(previousRead) = self.previousRead {
            // ReadCoordinateComparator returns the *difference* across contigs;
            // GATK tests cmpDiff == 1, not every positive result.
            let first = self
                .header
                .getSequenceIndex(previousRead.getReferenceName());
            let second = self.header.getSequenceIndex(newRead.getReferenceName());
            let cmpDiff = if first == -1 {
                i32::from(second != -1)
            } else if second == -1 {
                -1
            } else if first != second {
                first.wrapping_sub(second)
            } else {
                previousRead
                    .getAlignmentStart()
                    .cmp(&newRead.getAlignmentStart()) as i32
            };
            if cmpDiff == 1 {
                return Err(Failure(3,format!("java.lang.IllegalStateException: Reads must be coordinate sorted (earlier {} later {})",commonToString(previousRead)?,commonToString(newRead)?)));
            }
            if cmpDiff != 0 {
                self.finalizeReservoir(true)?;
            }
        }
        Ok(())
    }
    fn finalizeReservoir(&mut self, expected: bool) -> HtsResult<()> {
        let reads = self.reservoir.consumeFinalizedItems();
        if expected && reads.len() == 0 {
            return Err(Failure(3,"org.broadinstitute.hellbender.exceptions.GATKException$ShouldNeverReachHereException: Expected downsampled items to be present when none are".into()));
        }
        self.finalizedReads.extend(reads);
        self.previousRead = None;
        Ok(())
    }
    pub fn signalEndOfInput(&mut self) -> HtsResult<()> {
        self.finalizeReservoir(false)
    }
    pub fn consumeFinalizedItems(
        &mut self,
    ) -> std::collections::vec_deque::Drain<'_, &'a SAMRecord> {
        self.finalizedReads.drain(..)
    }
    pub(crate) fn nextFinalized(&mut self) -> Option<&'a SAMRecord> {
        self.finalizedReads.pop_front()
    }
}
