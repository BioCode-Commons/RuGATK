//! ReadClipper.java, deferred operations for ClipReads.
//! All matching observes the original read before any bases are replaced.
#![allow(non_snake_case)]
use crate::{
    clipping_op_native::ClippingOp, clipping_representation::ClippingRepresentation,
    failure::HtsResult, queryname_sam::sam_error,
};
use ruhtsjdk::htsjdk::samtools::SAMRecord;

#[derive(Default)]
pub(crate) struct ReadClipper {
    ops: Vec<ClippingOp>,
    ranges: Vec<(i32, i32)>,
    scratch: Vec<u8>,
}

impl ReadClipper {
    pub(crate) fn hardClipAdaptorSequence(read: &mut SAMRecord) -> HtsResult<()> {
        let boundary = crate::read_utils_native::getAdaptorBoundary(read)?;
        let start = read.getAlignmentStart();
        if boundary < start || boundary > read.getAlignmentEnd().map_err(sam_error)? {
            return Ok(());
        }
        let cigar = read.getCigar().map_err(sam_error)?;
        let soft_start = start - Self::softBounds(cigar).0;
        let Some((offset, op)) = crate::read_utils_native::getReadIndexForReferenceCoordinate(
            soft_start, cigar, boundary,
        ) else {
            return Ok(());
        };
        let clip = if read.getReadNegativeStrandFlag() {
            ClippingOp {
                start: 0,
                stop: offset - i32::from(!op.consumesReadBases()),
            }
        } else {
            ClippingOp {
                start: offset,
                stop: read.getReadLength() - 1,
            }
        };
        if clip.start <= clip.stop {
            clip.applyHardClipBases(read)?;
        }
        Ok(())
    }
    fn softBounds(cigar: &ruhtsjdk::htsjdk::samtools::Cigar) -> (i32, i32) {
        use ruhtsjdk::htsjdk::samtools::CigarOperator;
        let elements = cigar.getCigarElements();
        let left = elements
            .iter()
            .find(|e| e.getOperator() != CigarOperator::H);
        let right = elements
            .iter()
            .rev()
            .find(|e| e.getOperator() != CigarOperator::H);
        (
            left.filter(|e| e.getOperator() == CigarOperator::S)
                .map_or(0, |e| e.getLength()),
            right
                .filter(|e| e.getOperator() == CigarOperator::S)
                .map_or(0, |e| e.getLength()),
        )
    }
    pub(crate) fn hardClipSoftClippedBases(read: &mut SAMRecord) -> HtsResult<()> {
        let length = read.getReadLength();
        if length == 0 {
            return Ok(());
        }
        let (left, right) = Self::softBounds(read.getCigar().map_err(sam_error)?);
        if right > 0 {
            ClippingOp {
                start: length - right,
                stop: length - 1,
            }
            .applyHardClipBases(read)?;
        }
        if left > 0 && read.getReadLength() != 0 {
            ClippingOp {
                start: 0,
                stop: left - 1,
            }
            .applyHardClipBases(read)?;
        }
        Ok(())
    }
    pub(crate) fn addOp(&mut self, op: ClippingOp) {
        self.ops.push(op);
    }

    pub(crate) fn clipRead(
        &mut self,
        read: &mut SAMRecord,
        algorithm: ClippingRepresentation,
        bam: bool,
        validQualityBytes: bool,
    ) -> HtsResult<bool> {
        if self.ops.is_empty() {
            return Ok(false);
        }
        if !algorithm.presorted() {
            use ClippingRepresentation::*;
            for mut op in self.ops.drain(..) {
                // Hard clipping may have shortened a previous operation's read.
                let len = read.getReadLength();
                if op.start >= len {
                    continue;
                }
                op.stop = op.stop.min(len - 1);
                match algorithm {
                    SOFTCLIP_BASES => op.applySoftClipBases(read)?,
                    HARDCLIP_BASES => op.applyHardClipBasesWithBuffer(
                        read,
                        (bam && validQualityBytes).then_some(&mut self.scratch),
                    )?,
                    REVERT_SOFTCLIPPED_BASES => ClippingOp::applyRevertSoftClippedBases(read)?,
                    _ => unreachable!("position-preserving operation"),
                }
            }
            return Ok(true);
        }
        // The adapter validates signed quality bytes after each operation.
        // Keep that order for damaged qualities even if a later op masks them.
        if bam && (algorithm == ClippingRepresentation::WRITE_NS || validQualityBytes) {
            let len = read.getReadLength();
            self.ranges.clear();
            self.ranges.extend(
                self.ops
                    .iter()
                    .map(|op| (op.start, op.stop.min(len - 1).wrapping_add(1))),
            );
            if read.try_mask_bam_ranges(
                &self.ranges,
                algorithm != ClippingRepresentation::WRITE_Q0S,
                algorithm != ClippingRepresentation::WRITE_NS,
                &mut self.scratch,
            ) {
                self.ops.clear();
                return Ok(true);
            }
        }
        // These three algorithms preserve the read length. Materialize each
        // modified buffer once and invalidate the original BAM payload.
        let mut bases = if algorithm != ClippingRepresentation::WRITE_Q0S {
            Some(
                read.tryGetReadBases()
                    .map_err(sam_error)?
                    .unwrap_or_default()
                    .to_vec(),
            )
        } else {
            None
        };
        let mut quals = if algorithm != ClippingRepresentation::WRITE_NS {
            Some(
                read.tryGetBaseQualities()
                    .map_err(sam_error)?
                    .unwrap_or_default()
                    .to_vec(),
            )
        } else {
            None
        };
        let len = read.getReadLength();
        for mut op in self.ops.drain(..) {
            if op.start >= len {
                continue;
            }
            op.stop = op.stop.min(len - 1);
            if let Some(b) = &mut bases {
                op.overwriteFromStartToStop(b, b'N')?;
            }
            if let Some(q) = &mut quals {
                op.overwriteFromStartToStop(q, 0)?;
                if !validQualityBytes {
                    ClippingOp::checkQualities(q)?;
                }
            }
        }
        if let Some(b) = bases {
            read.setReadBases(b);
        }
        if let Some(q) = quals {
            read.setBaseQualities(q);
        }
        Ok(true)
    }
}

impl ReadClipper {
    pub(crate) fn softClipByReadCoordinates(
        read: &mut SAMRecord, start: i32, stop: i32,
    ) -> HtsResult<()> {
        if read.getReadLength() == 0 || (start == 0 && stop == read.getReadLength() - 1) {
            return crate::clipping_op_native::emptyRead(read);
        }
        ClippingOp { start, stop }.applySoftClipBases(read)
    }

    fn softClipByReferenceCoordinates(
        read: &mut SAMRecord, left: bool, coordinate: i32,
    ) -> HtsResult<()> {
        use crate::read_utils_native::getReadIndexForReferenceCoordinate;
        let len = read.getReadLength();
        if len == 0 { return Ok(()); }
        if !crate::read_walker_native::mapped(read) {
            return Err(crate::queryname_sam::exception(
                "org.broadinstitute.hellbender.exceptions.GATKException",
                format!("Cannot soft-clip read {} UNMAPPED by reference coordinates because it is unmapped",
                    read.getReadName().unwrap_or("null")),
            ));
        }
        let soft_start = crate::read_utils_native::getSoftStart(read)?;
        let cigar = read.getCigar().map_err(sam_error)?;
        let Some((offset, op)) = getReadIndexForReferenceCoordinate(soft_start, cigar, coordinate) else {
            return Ok(());
        };
        let (start, stop) = if left {
            (0, offset - i32::from(!op.consumesReadBases()))
        } else {
            (offset, read.getReadLength() - 1)
        };
        if stop == -1 { return Ok(()); }
        if start < 0 || stop >= len {
            return Err(crate::queryname_sam::exception(
                "org.broadinstitute.hellbender.exceptions.GATKException",
                "Trying to clip before the start or after the end of a read",
            ));
        }
        if start > stop {
            let name = read.getReadName().unwrap_or("null");
            let cigar = read.getCigar().map_err(sam_error)?;
            let description = if cigar.isEmpty() {
                format!("{name} UNMAPPED")
            } else {
                format!("{name} {}:{}-{}", read.getReferenceName(),
                    read.getAlignmentStart(), read.getAlignmentEnd().map_err(sam_error)?)
            };
            return Err(crate::queryname_sam::exception(
                "org.broadinstitute.hellbender.exceptions.GATKException",
                format!("START ({start}) > ({stop}) STOP -- this should never happen, please check read: {description} (CIGAR: {cigar})"),
            ));
        }
        ClippingOp { start, stop }.applySoftClipBases(read)
    }

    pub(crate) fn softClipToRegionIncludingClippedBases(
        read: &mut SAMRecord, refStart: i32, refStop: i32,
    ) -> HtsResult<()> {
        let start = read.getUnclippedStart().map_err(sam_error)?;
        let span = read.getCigar().map_err(sam_error)?.getCigarElements().iter()
            .filter(|e| e.getOperator().consumesReferenceBases() || e.getOperator().isClipping())
            .fold(0i32, |sum, e| sum.wrapping_add(e.getLength()));
        let stop = start.wrapping_add(span).wrapping_sub(1);
        if start > refStop || stop < refStart {
            return crate::clipping_op_native::emptyRead(read);
        }
        // When both tails are clipped, clip the right tail first. The next
        // reference coordinate is then interpreted in that updated CIGAR.
        if stop > refStop {
            if start < refStart && (read.getReadLength() == 0
                || refStart.wrapping_sub(1) == refStop.wrapping_add(1))
            {
                return crate::clipping_op_native::emptyRead(read);
            }
            Self::softClipByReferenceCoordinates(read, false, refStop.wrapping_add(1))?;
            if start < refStart && refStart.wrapping_sub(1) > read.getAlignmentEnd().map_err(sam_error)? {
                return crate::clipping_op_native::emptyRead(read);
            }
        }
        if start < refStart {
            Self::softClipByReferenceCoordinates(read, true, refStart.wrapping_sub(1))?;
        }
        Ok(())
    }
}
