//! Mapped HC region reads and pileup-detection reads.
//! All clipping is performed on a separate read before replacing the region.
use crate::{
    failure::HtsResult,
    queryname_sam::{exception, sam_error},
    read_clipper_native::ReadClipper,
    read_coordinate_comparator_native::ReadCoordinateComparator,
    read_utils_native::hasWellDefinedFragmentSize,
    read_walker_native::mapped,
    reference_confidence_model::{ORIGINAL_SOFTCLIP_END_TAG, ORIGINAL_SOFTCLIP_START_TAG},
    simple_interval::SimpleInterval,
};
use ruhtsjdk::htsjdk::samtools::{SAMFileHeader, SAMRecord, SAMTagValue};
use std::{borrow::BorrowMut, rc::Rc};

pub struct AssemblyRegionReads<'a> {
    pub paddedSpan: &'a SimpleInterval,
    pub reads: Vec<SAMRecord>,
    pub hardClippedPileupReads: Vec<SAMRecord>,
    pub finalized: bool,
}

pub struct FinalizationOptions {
    pub errorCorrectReads: bool,
    pub dontUseSoftClippedBases: bool,
    pub minTailQuality: i8,
    pub correctOverlappingBaseQualities: bool,
    pub softClipLowQualityEnds: bool,
    pub overrideSoftclipFragmentCheck: bool,
    pub trackHardclippedReads: bool,
}

impl FinalizationOptions {
    pub fn forCaller(
        caller: &crate::assembly_based_caller_argument_collection::AssemblyBasedCallerArgumentCollection,
        correctOverlappingBaseQualities: bool,
        trackHardclippedReads: bool,
    ) -> Self {
        Self {
            errorCorrectReads: caller.assemblerArgs.assemblerArgs.errorCorrectReads,
            dontUseSoftClippedBases: caller.dontUseSoftClippedBases,
            minTailQuality: caller.minBaseQualityScore.wrapping_sub(1),
            correctOverlappingBaseQualities,
            softClipLowQualityEnds: caller.softClipLowQualityEnds,
            overrideSoftclipFragmentCheck: caller.overrideSoftclipFragmentCheck,
            trackHardclippedReads,
        }
    }
}

fn revertSoftClippedBases<R: BorrowMut<SAMRecord>>(
    mut input: R,
    own: impl FnOnce(R) -> SAMRecord,
) -> HtsResult<SAMRecord> {
    let original: &mut SAMRecord = input.borrow_mut();
    let start = original.getAlignmentStart();
    let end = original.getAlignmentEnd().map_err(sam_error)?;
    let tag = |rec: &mut SAMRecord| -> HtsResult<()> {
        rec.setAttribute(ORIGINAL_SOFTCLIP_START_TAG, SAMTagValue::Integer(start))
            .map_err(|e| sam_error(e.into()))?;
        rec.setAttribute(ORIGINAL_SOFTCLIP_END_TAG, SAMTagValue::Integer(end))
            .map_err(|e| sam_error(e.into()))?;
        Ok(())
    };
    // ClippingOp.apply(REVERT_SOFTCLIPPED_BASES) copies every nonempty
    // read, even when its CIGAR has no terminal clip. Keep these tags
    // off the independent hard-clipped pileup track.
    if original.getReadLength() != 0 {
        let mut out = own(input);
        ReadClipper::revertSoftClippedBases(&mut out)?;
        tag(&mut out)?;
        Ok(out)
    } else {
        tag(original)?;
        Ok(own(input))
    }
}

fn HardClipAndPossiblyAddToCollection(
    span: &SimpleInterval,
    destination: &mut Vec<SAMRecord>,
    mut read: SAMRecord,
) -> HtsResult<()> {
    if !mapped(&read) || read.getAlignmentStart() > read.getAlignmentEnd().map_err(sam_error)? {
        return Ok(());
    }
    ReadClipper::hardClipAdaptorSequence(&mut read)?;
    if read.getReadLength() == 0 || read.getCigar().map_err(sam_error)?.getReadLength() <= 0 {
        return Ok(());
    }
    let overlaps = read.getReferenceName() == span.getContig()
        && read.getAlignmentStart() <= span.getEnd()
        && read.getAlignmentEnd().map_err(sam_error)? >= span.getStart();
    ReadClipper::hardClipToRegion(&mut read, span.getStart(), span.getEnd())?;
    if read.getAlignmentStart() <= read.getAlignmentEnd().map_err(sam_error)?
        && read.getReadLength() > 0
        && overlaps
    {
        destination.push(read);
    }
    Ok(())
}

pub fn finalizeRegion(
    region: &mut AssemblyRegionReads<'_>,
    readsHeader: &SAMFileHeader,
    sample: &str,
    args: &FinalizationOptions,
) -> HtsResult<()> {
    finalizeRegionWith(region, args, readsHeader, |reads| {
        super::cleanOverlappingReadPairs(reads, sample, readsHeader, true)
    })
}

/// Keep the one-sample entry point. With multiple samples a fragment name
/// is only unique within its sample, and sorting occurs before partitioning.
pub(super) fn finalizeRegionForSamples(
    region: &mut AssemblyRegionReads<'_>,
    readsHeader: &SAMFileHeader,
    samples: &impl crate::sample_list::SampleList,
    args: &FinalizationOptions,
) -> HtsResult<()> {
    if region.finalized {
        return Ok(());
    }
    finalizeRegionWith(region, args, readsHeader, cleaner(samples, readsHeader))
}

fn cleaner<'a>(
    samples: &'a impl crate::sample_list::SampleList,
    readsHeader: &'a SAMFileHeader,
) -> impl FnMut(&mut [SAMRecord]) -> HtsResult<()> + 'a {
    let sample = if samples.numberOfSamples() == 1 {
        samples.getSample(0).ok().and_then(|name| String::from_utf16(name).ok())
    } else {
        None
    };
    move |reads| match sample.as_deref() {
        Some(name) => super::cleanOverlappingReadPairs(reads, name, readsHeader, true),
        None => cleanOverlappingReadPairs(reads, samples, readsHeader),
    }
}

fn cleanOverlappingReadPairs(
    reads: &mut [SAMRecord],
    samples: &impl crate::sample_list::SampleList,
    header: &SAMFileHeader,
) -> HtsResult<()> {
    let mut groups = vec![Vec::new(); samples.numberOfSamples() as usize];
    let mut name = Vec::new();
    let missing = || {
        exception("java.lang.NullPointerException","Cannot invoke \"java.util.List.add(Object)\" because the return value of \"java.util.Map.get(Object)\" is null")
    };
    for (i, r) in reads.iter().enumerate() {
        let rg = crate::read_walker_native::library::read_group(r)?;
        let sample = header
            .getReadGroup(rg)
            .and_then(|g| g.getSample())
            .ok_or_else(missing)?;
        name.clear();
        name.extend(sample.encode_utf16());
        let idx = samples.indexOfSample(Some(&name)).map_err(|_| missing())?;
        groups.get_mut(idx as usize).ok_or_else(missing)?.push(i);
    }
    for group in groups {
        let input = group.into_iter().map(|i| (i, &reads[i]));
        for (i, j) in crate::fragment_collection_native::createFromIndexedReads(input)? {
            let (first, second) = reads.split_at_mut(j);
            super::fragment_utils::adjustQualsOfOverlappingPairedFragments(
                &mut first[i],
                &mut second[0],
                true,
            )?;
        }
    }
    Ok(())
}

fn finalizeRegionWith(
    region: &mut AssemblyRegionReads<'_>,
    args: &FinalizationOptions,
    readsHeader: &SAMFileHeader,
    clean: impl FnMut(&mut [SAMRecord]) -> HtsResult<()>,
) -> HtsResult<()> {
    if region.finalized {
        return Ok(());
    }
    let tracks = clipReads(region.paddedSpan, args, region.reads.iter_mut(), |r| r.clone())?;
    finishRegion(region, tracks, args, readsHeader, clean)
}

impl<'a> AssemblyRegionReads<'a> {
    /// A streaming region has no second owner once a read leaves the
    /// overlap window. Take that read directly. If another region still
    /// uses it, clone once before clipping so the next region sees the
    /// original CIGAR, base qualities and attributes.
    pub fn finalizeSharedReads(
        paddedSpan: &'a SimpleInterval,
        reads: Vec<Rc<SAMRecord>>,
        readsHeader: &SAMFileHeader,
        samples: &impl crate::sample_list::SampleList,
        args: &FinalizationOptions,
    ) -> HtsResult<Self> {
        let clean = cleaner(samples, readsHeader);
        let input = reads.into_iter().map(Rc::unwrap_or_clone);
        let tracks = clipReads(paddedSpan, args, input, std::convert::identity)?;
        let mut region = Self {
            paddedSpan, reads: Vec::new(), hardClippedPileupReads: Vec::new(), finalized: false,
        };
        finishRegion(&mut region, tracks, args, readsHeader, clean)?;
        Ok(region)
    }
}

type Tracks = (Vec<SAMRecord>, Vec<SAMRecord>);

fn prepareRead<R: BorrowMut<SAMRecord>>(
    input: R,
    hardClip: bool,
    own: impl FnOnce(R) -> SAMRecord,
) -> HtsResult<SAMRecord> {
    if !hardClip {
        return revertSoftClippedBases(input, own);
    }
    let mut read = own(input);
    ReadClipper::hardClipSoftClippedBases(&mut read)?;
    Ok(read)
}

fn clipReads<R: BorrowMut<SAMRecord>>(
    paddedSpan: &SimpleInterval,
    args: &FinalizationOptions,
    input: impl ExactSizeIterator<Item = R>,
    own: impl Fn(R) -> SAMRecord,
) -> HtsResult<Tracks> {
    const MIN_TAIL_QUALITY_WITH_ERROR_CORRECTION: i8 = 6;
    let minTailQualityToUse = if args.errorCorrectReads {
        MIN_TAIL_QUALITY_WITH_ERROR_CORRECTION
    } else {
        args.minTailQuality
    };
    let mut reads = Vec::with_capacity(input.len());
    let mut hard = Vec::new();
    if args.trackHardclippedReads {
        hard.reserve(input.len());
    }
    let mut clipper = ReadClipper::default();
    for mut item in input {
        let original: &mut SAMRecord = item.borrow_mut();
        let hardClip = args.dontUseSoftClippedBases
            || !(args.overrideSoftclipFragmentCheck || hasWellDefinedFragmentSize(original)?);
        let identical = hardClip && !args.softClipLowQualityEnds;
        let (mut read, secondary) = if args.trackHardclippedReads {
            (prepareRead(original, hardClip, |r| r.clone())?, Some(item))
        } else {
            (prepareRead(item, hardClip, &own)?, None)
        };
        if args.softClipLowQualityEnds {
            clipper.softClipLowQualEnds(&mut read, minTailQualityToUse)?;
        } else {
            clipper.hardClipLowQualEnds(&mut read, minTailQualityToUse)?;
        }
        let before = reads.len();
        HardClipAndPossiblyAddToCollection(paddedSpan, &mut reads, read)?;
        if let Some(mut item) = secondary {
            if identical {
                // Both pipelines perform only hard clips. Each nonempty
                // cut strictly decreases the length. Reuse the decision
                // only when the first track was discarded or was untouched.
                let Some(primary) = reads.get(before) else { continue };
                let original: &mut SAMRecord = item.borrow_mut();
                if primary.getReadLength() == original.getReadLength() {
                    hard.push(own(item));
                    continue;
                }
                // Clipped arrays and flow tags must be independent. A
                // shallow clone of the first result would alias them.
            }
            let mut copy = own(item);
            ReadClipper::hardClipSoftClippedBases(&mut copy)?;
            clipper.hardClipLowQualEnds(&mut copy, minTailQualityToUse)?;
            HardClipAndPossiblyAddToCollection(paddedSpan, &mut hard, copy)?;
        }
    }
    Ok((reads, hard))
}

fn finishRegion(
    region: &mut AssemblyRegionReads<'_>,
    (mut reads, mut hard): Tracks,
    args: &FinalizationOptions,
    readsHeader: &SAMFileHeader,
    mut clean: impl FnMut(&mut [SAMRecord]) -> HtsResult<()>,
) -> HtsResult<()> {
    let comparator = ReadCoordinateComparator {
        header: readsHeader,
    };
    reads.sort_by(|a, b| comparator.compare(a, b));
    hard.sort_by(|a, b| comparator.compare(a, b));
    if args.correctOverlappingBaseQualities {
        clean(&mut reads)?;
        clean(&mut hard)?;
    }
    // AssemblyRegion.clearReads also drops the previous pileup track.
    region.reads.clear();
    region.hardClippedPileupReads.clear();
    // Move whole vectors after checking addAll in order. On failure leave
    // only the records that preceded the failed addition in the region.
    for (mut source, target) in [
        (reads, &mut region.reads),
        (hard, &mut region.hardClippedPileupReads),
    ] {
        for index in 0..source.len() {
            let check = || -> HtsResult<()> {
                let r = &source[index];
                let start = r.getAlignmentStart();
                let end = r.getAlignmentEnd().map_err(sam_error)?;
                if r.getReferenceName() != region.paddedSpan.getContig()
                    || start > region.paddedSpan.getEnd()
                    || end < region.paddedSpan.getStart()
                {
                    return Err(exception(
                        "java.lang.IllegalArgumentException",
                        format!(
                        "Read location {}:{}-{} doesn't overlap with active region padded span {}",
                        r.getReferenceName(),start,end,region.paddedSpan),
                    ));
                }
                // Every accepted read is on the region contig.
                if index > 0 && source[index - 1].getAlignmentStart() > start {
                    return Err(exception(
                        "java.lang.IllegalArgumentException",
                        "Attempting to add a read to ActiveRegion out of order w.r.t. other reads",
                    ));
                }
                Ok(())
            };
            if let Err(e) = check() {
                source.truncate(index);
                *target = source;
                return Err(e);
            }
        }
        *target = source;
    }
    region.finalized = true;
    Ok(())
}
