//! Remove terminal soft clips or insertions that match the mate-side reference.
#![allow(non_snake_case)]
use crate::{
    base_utils::getComplement,
    clipping_op_native::ClippingOp,
    clipping_representation::ClippingRepresentation,
    failure::HtsResult,
    queryname_sam::{exception, sam_error},
    read_clipper_native::ReadClipper,
    read_utils_native::{getAdaptorBoundary, CANNOT_COMPUTE_ADAPTOR_BOUNDARY},
    reference_context_native::ReferenceContext,
    simple_interval::SimpleInterval,
};
use ruhtsjdk::htsjdk::samtools::{CigarOperator, SAMRecord};

pub const MIN_FRACTION_OF_MATCHING_BASES: f64 = 0.9;

pub struct PalindromeArtifactClipReadTransformer {
    referenceDataSource: ReferenceContext,
    minPalindromeSize: i32,
    clipper: ReadClipper,
}

impl PalindromeArtifactClipReadTransformer {
    pub fn new(referenceDataSource: ReferenceContext, minPalindromeSize: i32) -> HtsResult<Self> {
        referenceDataSource.getSequenceDictionary()?;
        Ok(Self {
            referenceDataSource,
            minPalindromeSize,
            clipper: ReadClipper::default(),
        })
    }

    /// Mutate a caller-owned record only on a positive match. Unchanged
    /// records retain their deferred BAM fields, including qualities and tags.
    pub fn apply(&mut self, read: &mut SAMRecord) -> HtsResult<()> {
        let boundary = getAdaptorBoundary(read)?;
        if read.getFlags() & 3 != 3 || boundary == CANNOT_COMPUTE_ADAPTOR_BOUNDARY {
            return Ok(());
        }
        let cigar = read.getCigar().map_err(sam_error)?;
        let upstream = read.getInferredInsertSize() > 0;
        let edge=if upstream {cigar.getFirstCigarElement()}else{cigar.getLastCigarElement()}
            .ok_or_else(||exception("java.lang.NullPointerException","Cannot invoke \"htsjdk.samtools.CigarElement.getOperator()\" because the return value of \"htsjdk.samtools.Cigar.getFirstCigarElement()\" is null"))?;
        if !matches!(edge.getOperator(), CigarOperator::S | CigarOperator::I) {
            return Ok(());
        }
        let artifact = edge.getLength();
        let length = read.getReadLength();
        let compare = artifact.wrapping_add(self.minPalindromeSize).min(length);
        let contig = read.getReferenceName();
        let (refStart, refEnd) = if upstream {
            (boundary.wrapping_sub(compare), boundary.wrapping_sub(1))
        } else {
            (boundary.wrapping_add(1), boundary.wrapping_add(compare))
        };
        let Some(record) = self
            .referenceDataSource
            .getSequenceDictionary()?
            .getSequence(contig)
        else {
            return Ok(());
        };
        if refStart < 1 || refEnd > record.getSequenceLength() {
            return Ok(());
        }
        if (upstream && refStart < read.getAlignmentStart())
            || (!upstream && read.getAlignmentEnd().map_err(sam_error)? < refEnd)
        {
            return Ok(());
        }
        if refEnd < refStart {
            SimpleInterval::new(Some(contig), refStart, refEnd)
                .map_err(|e| exception(e.class, e.message))?;
        }
        let reference = self
            .referenceDataSource
            .getBases(contig, refStart, refEnd)?;
        let bases = read.getReadBases().unwrap_or_default();
        let mut matched = 0;
        let mut index = if upstream { compare } else { length };
        for &base in reference.iter() {
            index = index.wrapping_sub(1);
            let complement = getComplement(base)
                .map_err(|message| exception("java.lang.IllegalArgumentException", message))?;
            let &actual = bases.get(index as usize).ok_or_else(|| {
                exception(
                    "java.lang.ArrayIndexOutOfBoundsException",
                    format!("Index {index} out of bounds for length {}", bases.len()),
                )
            })?;
            matched += i32::from(complement == actual);
        }
        if f64::from(matched) / f64::from(compare) >= MIN_FRACTION_OF_MATCHING_BASES {
            let op = if upstream {
                ClippingOp {
                    start: 0,
                    stop: artifact.wrapping_sub(1),
                }
            } else {
                // ReadClipper clamps this inclusive stop to length - 1.
                ClippingOp {
                    start: length.wrapping_sub(artifact),
                    stop: length,
                }
            };
            self.clipper.addOp(op);
            self.clipper
                .clipRead(read, ClippingRepresentation::HARDCLIP_BASES, false, false)?;
        }
        Ok(())
    }
    pub fn close(self) -> HtsResult<()> {
        self.referenceDataSource.close()
    }
}
