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

fn revertSoftClippedBases(original: &mut SAMRecord) -> HtsResult<SAMRecord> {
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
        let mut out = original.clone();
        ReadClipper::revertSoftClippedBases(&mut out)?;
        tag(&mut out)?;
        Ok(out)
    } else {
        tag(original)?;
        Ok(original.clone())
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
    if samples.numberOfSamples() == 1 {
        if let Ok(name) = samples.getSample(0) {
            if let Ok(name) = String::from_utf16(name) {
                return finalizeRegion(region, readsHeader, &name, args);
            }
        }
    }
    finalizeRegionWith(region, args, readsHeader, |reads| {
        cleanOverlappingReadPairs(reads, samples, readsHeader, true, None, None)
    })
}

pub(crate) fn cleanOverlappingReadPairs(
    reads: &mut [SAMRecord],
    samples: &impl crate::sample_list::SampleList,
    header: &SAMFileHeader,
    setConflictingToZero: bool,
    halfOfPcrSnvQual: Option<i32>,
    halfOfPcrIndelQual: Option<i32>,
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
                setConflictingToZero,
                halfOfPcrSnvQual,
                halfOfPcrIndelQual,
            )?;
        }
    }
    Ok(())
}

fn finalizeRegionWith(
    region: &mut AssemblyRegionReads<'_>,
    args: &FinalizationOptions,
    readsHeader: &SAMFileHeader,
    mut clean: impl FnMut(&mut [SAMRecord]) -> HtsResult<()>,
) -> HtsResult<()> {
    if region.finalized {
        return Ok(());
    }
    const MIN_TAIL_QUALITY_WITH_ERROR_CORRECTION: i8 = 6;
    let minTailQualityToUse = if args.errorCorrectReads {
        MIN_TAIL_QUALITY_WITH_ERROR_CORRECTION
    } else {
        args.minTailQuality
    };
    let mut reads = Vec::with_capacity(region.reads.len());
    let mut hard = Vec::new();
    if args.trackHardclippedReads {
        hard.reserve(region.reads.len());
    }
    let mut clipper = ReadClipper::default();
    for original in &mut region.reads {
        let mut read = if args.dontUseSoftClippedBases
            || !(args.overrideSoftclipFragmentCheck || hasWellDefinedFragmentSize(original)?)
        {
            let mut copy = original.clone();
            ReadClipper::hardClipSoftClippedBases(&mut copy)?;
            copy
        } else {
            revertSoftClippedBases(original)?
        };
        if args.softClipLowQualityEnds {
            clipper.softClipLowQualEnds(&mut read, minTailQualityToUse)?;
        } else {
            clipper.hardClipLowQualEnds(&mut read, minTailQualityToUse)?;
        }
        HardClipAndPossiblyAddToCollection(region.paddedSpan, &mut reads, read)?;
        if args.trackHardclippedReads {
            let mut copy = original.clone();
            ReadClipper::hardClipSoftClippedBases(&mut copy)?;
            clipper.hardClipLowQualEnds(&mut copy, minTailQualityToUse)?;
            HardClipAndPossiblyAddToCollection(region.paddedSpan, &mut hard, copy)?;
        }
    }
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
