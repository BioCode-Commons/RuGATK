//! Default HC assembly inputs before graph construction. This owned projection
//! excludes the separate annotation pileup and preserves the original records
//! shared by consecutive padded regions.
#![allow(non_snake_case)]
use crate::{
    assembly_region::AssemblyRegion,
    fragment_collection, fragment_utils,
    instance_method::invoke,
    locus_iterator_by_state::LocusRead,
    read_clipper::{
        hardClipAdaptorSequence, hardClipLowQualEnds, hardClipSoftClippedBases, hardClipToRegion,
        revertSoftClippedBases, softClipLowQualEnds,
    },
    read_coordinate_comparator::ReadCoordinateComparator,
    read_utils::{getSAMFlagsForRead, hasWellDefinedFragmentSize},
    reference_types::{Failure, HtsResult},
    sam_record_read::{Methods, ReadData},
};
use jni::{objects::GlobalRef, JNIEnv};

pub const EXT_COLLAPSED_TAG: &str = "XC";

pub struct AssemblyRead {
    pub(crate) read: LocusRead,
    pub(crate) mateStart: i32,
}
impl AssemblyRead {
    /// ReadThreadingAssembler strips soft clips from the corrected read list,
    /// after finalizeRegion has sorted reads and handled overlapping mates.
    pub fn hardClipSoftClippedBases(mut self) -> HtsResult<Self> {
        hardClipSoftClippedBases(&mut self.read)?;
        Ok(self)
    }
    pub fn getName(&self) -> &str {
        self.read.getName()
    }
    pub fn getSampleName(&self) -> Option<&str> {
        self.read.getSampleName()
    }
    pub fn getBases(&self) -> &[u8] {
        &self.read.bases
    }
    pub fn getBaseQualities(&self) -> &[u8] {
        &self.read.quals
    }
    pub fn getStart(&self) -> i32 {
        self.read.start
    }
    pub fn getEnd(&self) -> i32 {
        self.read.end
    }
    pub fn getCigarElements(&self) -> &[crate::cigar_utils::CigarElement] {
        &self.read.cigar
    }
}

pub struct AssemblyReadArguments {
    pub minBaseQualityScore: i8,
    pub dontUseSoftClippedBases: bool,
    pub overrideSoftclipFragmentCheck: bool,
    pub correctOverlappingBaseQualities: bool,
}
impl Default for AssemblyReadArguments {
    fn default() -> Self {
        Self {
            minBaseQualityScore: 10,
            dontUseSoftClippedBases: false,
            overrideSoftclipFragmentCheck: false,
            correctOverlappingBaseQualities: true,
        }
    }
}

fn HardClipAndPossiblyAddToCollection(
    region: &AssemblyRegion,
    entry: &mut AssemblyRead,
    validOrientation: bool,
) -> HtsResult<bool> {
    let read = &mut entry.read;
    if read.start > read.end {
        return Ok(false);
    }
    hardClipAdaptorSequence(read, entry.mateStart, validOrientation)?;
    if read.bases.is_empty() || !read.cigar.iter().any(|x| x.consumes_read_bases) {
        return Ok(false);
    }
    let span = region.getPaddedSpan();
    if read.contig != span.getContig() {
        return Ok(false);
    }
    hardClipToRegion(read, span.getStart(), span.getEnd())?;
    Ok(read.start <= read.end && !read.bases.is_empty())
}

fn cleanOverlappingReadPairs(reads: &mut [AssemblyRead]) -> HtsResult<()> {
    let mut by_sample = std::collections::BTreeMap::<String, Vec<usize>>::new();
    for (i, r) in reads.iter().enumerate() {
        let sample = r.getSampleName().ok_or_else(|| {
            Failure(
                3,
                "java.lang.NullPointerException: missing read sample".into(),
            )
        })?;
        by_sample.entry(sample.to_owned()).or_default().push(i);
    }
    for sample in by_sample.values() {
        for (i, j) in fragment_collection::create(reads, sample)? {
            let (left, right) = reads.split_at_mut(j);
            fragment_utils::adjustQualsOfOverlappingPairedFragments(
                &mut left[i].read,
                &mut right[0].read,
            )?;
        }
    }
    Ok(())
}

pub fn finalizeRegion(
    env: &mut JNIEnv,
    region: &AssemblyRegion,
    args: &AssemblyReadArguments,
) -> HtsResult<Vec<AssemblyRead>> {
    finalizeRegionWithTailClipping(env, region, args, false)
}

pub fn finalizeRegionWithTailClipping(
    env: &mut JNIEnv,
    region: &AssemblyRegion,
    args: &AssemblyReadArguments,
    softClipLowQualityEnds: bool,
) -> HtsResult<Vec<AssemblyRead>> {
    let header = region.getHeader();
    let methods = env.with_local_frame(48, Methods::new)?;
    let minTailQuality = args.minBaseQualityScore.wrapping_sub(1);
    let mut kept: Vec<(GlobalRef, AssemblyRead)> = Vec::with_capacity(region.size());
    for original in region.getReads() {
        let item = env.with_local_frame(48, |env| -> HtsResult<_> {
            let obj = env.new_local_ref(&original)?;
            let mut data = ReadData::new(env, &methods, obj)?;
            let Some(mut read) = LocusRead::fromRecord::<true>(&mut data, header)? else {
                return Ok(None);
            };
            let flags = getSAMFlagsForRead(&mut data)?;
            let paired = flags & 9 == 1;
            let mateStart = if paired {
                invoke!(data.env, &data.obj, "getMateAlignmentStart", "()I", &[])?.i()?
            } else {
                0
            };
            if args.dontUseSoftClippedBases
                || (!args.overrideSoftclipFragmentCheck
                    && hasWellDefinedFragmentSize(&mut data, read.fragmentLength)?.is_none())
            {
                hardClipSoftClippedBases(&mut read)?;
            } else {
                revertSoftClippedBases(&mut read)?;
            }
            if softClipLowQualityEnds {
                softClipLowQualEnds(&mut read, minTailQuality)?;
            } else {
                hardClipLowQualEnds(&mut read, minTailQuality)?;
            }
            let mut item = AssemblyRead { read, mateStart };
            let opposite = paired && matches!(flags & 48, 16 | 32);
            Ok(HardClipAndPossiblyAddToCollection(region, &mut item, opposite)?.then_some(item))
        })?;
        if let Some(item) = item {
            kept.push((original, item));
        }
    }
    let comparator = ReadCoordinateComparator::new(env, header)?;
    let mut error = None;
    // All records overlap this contig. Clipping may move the coordinate but
    // leaves every tie-break field in the original HTSJDK object unchanged.
    kept.sort_by(|(a, x), (b, y)| {
        x.getStart().cmp(&y.getStart()).then_with(|| {
            if error.is_some() {
                return std::cmp::Ordering::Equal;
            }
            match comparator.compareAfterCoordinates(env, a.as_obj(), b.as_obj()) {
                Ok(order) => order.cmp(&0),
                Err(e) => {
                    error = Some(e);
                    std::cmp::Ordering::Equal
                }
            }
        })
    });
    if let Some(error) = error {
        return Err(error);
    }
    let mut reads = kept.into_iter().map(|(_, item)| item).collect::<Vec<_>>();
    if args.correctOverlappingBaseQualities {
        cleanOverlappingReadPairs(&mut reads)?;
    }
    Ok(reads)
}
