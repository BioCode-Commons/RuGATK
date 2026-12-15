//! Maintain one reservoir per alignment start. Global references retain the original
//! SAMRecords across submissions, including changes visible through another reference.
#![allow(non_snake_case)]
use crate::{
    downsampler::{Downsampler, DownsamplerStats},
    instance_method::invoke,
    read_coordinate_comparator::compareCoordinates,
    read_utils::readHasNoAssignedPosition,
    reads_downsampler::{ReadsDownsampler, SamplingRead},
    reference_types::{text, Failure, HtsResult},
    reservoir_downsampler::ReservoirDownsampler,
};
use jni::{
    objects::{GlobalRef, JObject},
    JNIEnv,
};
pub struct PositionalDownsampler {
    reservoir: ReservoirDownsampler<GlobalRef>,
    header: GlobalRef,
    previousRead: Option<GlobalRef>,
    finalizedReads: Vec<GlobalRef>,
    stats: DownsamplerStats,
}
impl PositionalDownsampler {
    pub fn new(env: &mut JNIEnv, targetCoverage: i32, header: &JObject) -> HtsResult<Self> {
        Self::withMode(env, targetCoverage, header, false)
    }
    pub fn withMode(
        env: &mut JNIEnv,
        targetCoverage: i32,
        header: &JObject,
        nonRandomDownsamplingMode: bool,
    ) -> HtsResult<Self> {
        if targetCoverage <= 0 {
            return Err(Failure(
                3,
                "java.lang.IllegalArgumentException: targetCoverage must be > 0".into(),
            ));
        }
        if header.is_null() {
            return Err(Failure(
                3,
                "java.lang.IllegalArgumentException: Null object is not allowed here.".into(),
            ));
        }
        let mut reservoir = ReservoirDownsampler::new(targetCoverage)?;
        reservoir.setNonRandomReplacementMode(nonRandomDownsamplingMode);
        Ok(Self {
            reservoir,
            header: env.new_global_ref(header)?,
            previousRead: None,
            finalizedReads: Vec::new(),
            stats: DownsamplerStats::default(),
        })
    }
    fn handlePositionalChange(&mut self, env: &mut JNIEnv, newRead: &GlobalRef) -> HtsResult<()> {
        if let Some(prev) = &self.previousRead {
            let diff =
                compareCoordinates(env, prev.as_obj(), newRead.as_obj(), self.header.as_obj())?;
            // The upstream check is equality with 1; cross-contig differences are raw index differences.
            if diff == 1 {
                let previous = commonToString(env, prev.as_obj())?;
                let next = commonToString(env, newRead.as_obj())?;
                return Err(Failure(3,format!("java.lang.IllegalStateException: Reads must be coordinate sorted (earlier {previous} later {next})")));
            }
            if diff != 0 {
                self.reservoir.signalEndOfInput();
                if !self.reservoir.hasFinalizedItems() {
                    return Err(Failure(3,"org.broadinstitute.hellbender.exceptions.GATKException$ShouldNeverReachHereException: Expected downsampled items to be present when none are".into()));
                }
                self.finalizeReservoir();
            }
        }
        Ok(())
    }
    fn finalizeReservoir(&mut self) {
        self.finalizedReads
            .extend(self.reservoir.consumeFinalizedItems());
        self.reservoir.resetStats();
        self.previousRead = None;
    }
}
impl Downsampler<GlobalRef> for PositionalDownsampler {
    fn submit(&mut self, env: &mut JNIEnv, newRead: GlobalRef) -> HtsResult<()> {
        newRead.nonNull("newRead")?;
        self.handlePositionalChange(env, &newRead)?;
        if readHasNoAssignedPosition(env, newRead.as_obj())? {
            self.finalizedReads.push(newRead.clone());
        } else {
            let before = self.reservoir.getNumberOfDiscardedItems();
            self.reservoir.submit(env, newRead.clone())?;
            self.stats.incrementNumberOfDiscardedItems(
                self.reservoir
                    .getNumberOfDiscardedItems()
                    .wrapping_sub(before),
            );
        }
        self.previousRead = Some(newRead);
        Ok(())
    }
    fn consumeFinalizedItems(&mut self) -> Vec<GlobalRef> {
        std::mem::take(&mut self.finalizedReads)
    }
    fn peekFinalized(&self) -> Option<&GlobalRef> {
        self.finalizedReads.first()
    }
    fn peekPending(&self) -> Option<&GlobalRef> {
        self.reservoir
            .peekFinalized()
            .or_else(|| self.reservoir.peekPending())
    }
    fn size(&self) -> i32 {
        (self.finalizedReads.len() as i32).wrapping_add(self.reservoir.size())
    }
    fn stats(&self) -> &DownsamplerStats {
        &self.stats
    }
    fn stats_mut(&mut self) -> &mut DownsamplerStats {
        &mut self.stats
    }
    fn signalEndOfInput(&mut self) {
        self.reservoir.signalEndOfInput();
        self.finalizeReservoir()
    }
    fn clearItems(&mut self) {
        self.reservoir.clearItems();
        self.reservoir.resetStats();
        self.finalizedReads.clear();
        self.previousRead = None;
    }
}
impl ReadsDownsampler<GlobalRef> for PositionalDownsampler {
    fn requiresCoordinateSortOrder(&self) -> bool {
        true
    }
    fn signalNoMoreReadsBefore(&mut self, env: &mut JNIEnv, read: &GlobalRef) -> HtsResult<()> {
        read.nonNull("Positional downsampler requires non-null reads")?;
        self.handlePositionalChange(env, read)
    }
}
pub(crate) fn commonToString(env: &mut JNIEnv, read: &JObject) -> HtsResult<String> {
    env.with_local_frame(10, |env| {
        let name = text(env, read, "getReadName")?;
        if invoke!(env, read, "getReadUnmappedFlag", "()Z", &[])?.z()?
            || readHasNoAssignedPosition(env, read)?
        {
            return Ok(format!("{name} UNMAPPED"));
        }
        let cigar = invoke!(env, read, "getCigar", "()Lhtsjdk/samtools/Cigar;", &[])?.l()?;
        if cigar.is_null() || invoke!(env, &cigar, "isEmpty", "()Z", &[])?.z()? {
            return Ok(format!("{name} UNMAPPED"));
        }
        let contig = text(env, read, "getReferenceName")?;
        let start = invoke!(env, read, "getAlignmentStart", "()I", &[])?.i()?;
        let end = invoke!(env, read, "getAlignmentEnd", "()I", &[])?.i()?;
        Ok(format!("{name} {contig}:{start}-{end}"))
    })
}
