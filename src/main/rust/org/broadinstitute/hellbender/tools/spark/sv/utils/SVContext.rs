//! A validated view of a biallelic structural variant and its breakpoints.
#![allow(non_snake_case)]
use crate::{
    failure::{Failure, HtsResult},
    gatksv_vcf_constants::{HOMOLOGY_LENGTH, SVLEN},
    paired_stranded_intervals::PairedStrandedIntervals,
    simple_interval::SimpleInterval,
    stranded_interval::StrandedInterval,
    sv_interval::SVInterval,
};
use ruhtsjdk::htsjdk::{
    samtools::{SAMFileHeader, SAMSequenceDictionary},
    variant::{variantcontext::{StructuralVariantType, VariantContext}, vcf::VCFConstants},
};
use std::cell::Cell;

const MISSING_END: i32 = -2;
const MISSING_LENGTH: i32 = -2;
pub const NO_LENGTH: i32 = -1;

pub struct SVContext<'v> {
    variant: &'v VariantContext,
    kind: StructuralVariantType,
    end: Cell<i32>,
    length: Cell<i32>,
}

fn invalid(message: impl std::fmt::Display) -> Failure {
    Failure(3, format!("java.lang.IllegalArgumentException: {message}"))
}

impl<'v> SVContext<'v> {
    pub fn of(variant: &'v VariantContext) -> HtsResult<Self> {
        let kind = variant.getStructuralVariantType().map_err(invalid)?
            .ok_or_else(|| invalid("the input variant-context is not structural; the SVTYPE annotation is missing"))?;
        if variant.getNAlleles() != 2 {
            return Err(invalid("structural variant context must be biallelic"));
        } else if !variant.getAlleles()[0].isReference() {
            return Err(invalid("the allele with index 0 must be reference"));
        } else if variant.getAlleles()[1].isReference() {
            return Err(invalid("the allele with index 1 must be non-reference"));
        }
        Ok(Self { variant, kind, end: Cell::new(MISSING_END), length: Cell::new(MISSING_LENGTH) })
    }

    pub fn getEnd(&self) -> HtsResult<i32> {
        if self.end.get() == MISSING_END {
            let mut end = self.variant.getAttributeAsInt(VCFConstants::END_KEY, MISSING_END)
                .map_err(invalid)?;
            if end == MISSING_END {
                end = if self.kind == StructuralVariantType::DEL {
                    self.variant.getStart().wrapping_add(self.getStructuralVariantLength()?)
                } else {
                    self.variant.getEnd()
                };
            }
            self.end.set(end);
        }
        Ok(self.end.get())
    }

    pub fn getStructuralVariantLength(&self) -> HtsResult<i32> {
        if self.length.get() == MISSING_LENGTH {
            let length = self.variant.getAttributeAsInt(SVLEN, NO_LENGTH).map_err(invalid)?;
            self.length.set(length.wrapping_abs());
        }
        Ok(self.length.get())
    }

    pub fn getBreakPointIntervals(
        &self, padding: i32, dictionary: &SAMSequenceDictionary, padForHomology: bool,
    ) -> HtsResult<Vec<SimpleInterval>> {
        if padding < 0 {
            return Err(invalid("the input padding must be 0 or greater"));
        }
        let name = self.variant.getContig();
        let contigLength = dictionary.getSequence(name)
            .ok_or_else(|| Failure(3, "java.lang.NullPointerException: Cannot invoke \"htsjdk.samtools.SAMSequenceRecord.getSequenceLength()\" because the return value of \"htsjdk.samtools.SAMSequenceDictionary.getSequence(String)\" is null".into()))?
            .getSequenceLength();
        let start = self.variant.getStart();
        match self.kind {
            StructuralVariantType::INS => Ok(vec![
                Self::composePaddedInterval(name, contigLength, start, start, padding)?,
            ]),
            StructuralVariantType::DEL => {
                let end = self.getEnd()?;
                let homology = if padForHomology {
                    self.variant.getAttributeAsInt(HOMOLOGY_LENGTH, 0).map_err(invalid)?
                } else { 0 };
                let first = start.wrapping_add(1);
                Ok(vec![
                    Self::composePaddedInterval(name, contigLength, first, first.wrapping_add(homology), padding)?,
                    Self::composePaddedInterval(name, contigLength, end, end.wrapping_add(homology), padding)?,
                ])
            }
            _ => Err(Failure(3, "java.lang.UnsupportedOperationException: currently only supported for INS and DELs".into())),
        }
    }

    fn composePaddedInterval(
        contig: &str, contigSize: i32, start: i32, end: i32, padding: i32,
    ) -> HtsResult<SimpleInterval> {
        let left = if padding > 0 { start.wrapping_sub(padding).wrapping_add(1) } else { start };
        let right = end.wrapping_add(padding);
        SimpleInterval::new(Some(contig), left.max(1), right.min(contigSize)).map_err(invalid)
    }

    pub fn getPairedStrandedIntervals(
        &self, metadata: Option<&SAMFileHeader>, referenceSequenceDictionary: &SAMSequenceDictionary,
        padding: i32,
    ) -> HtsResult<PairedStrandedIntervals> {
        if self.kind != StructuralVariantType::DEL {
            return Err(Failure(3, "java.lang.UnsupportedOperationException: currently only supported for DELs".into()));
        }
        let spans = self.getBreakPointIntervals(padding, referenceSequenceDictionary, true)?;
        // The upstream null-metadata path chooses default padding, then
        // dereferences metadata for the contig ID. Preserve the failure.
        let header = metadata.ok_or_else(|| Failure(3,
            "java.lang.NullPointerException: Cannot invoke \"org.broadinstitute.hellbender.tools.spark.sv.evidence.ReadMetadata.getContigID(String)\" because \"metadata\" is null".into()
        ))?;
        let interval = |span: &SimpleInterval| {
            let id = crate::sv_read_metadata::ReadMetadata::contigID(header, span.getContig())?;
            SVInterval::new(id, span.getStart(), span.getEnd().wrapping_add(1))
        };
        Ok(PairedStrandedIntervals::new(
            StrandedInterval::new(interval(&spans[0])?, true),
            StrandedInterval::new(interval(&spans[1])?, false),
        ))
    }
}
