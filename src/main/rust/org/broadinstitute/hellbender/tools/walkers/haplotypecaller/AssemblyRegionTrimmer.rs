//! Trimming of HC regions from ordered assembly events, without a Java
//! sequence dictionary or a genotyper debug stream.
#![allow(non_snake_case)]

use crate::{
    assembly_region_argument_collection::AssemblyRegionArgumentCollection,
    assembly_region_native::{AssemblyRegion, TrimmedRegion},
    failure::{Failure, HtsResult},
    haplotype_event_native::Event,
    queryname_sam::exception,
    reference_context_native::ReferenceContext,
    simple_interval::{with_dictionary, IntervalError, SimpleInterval},
    tandem_repeat_native::getNumTandemRepeatUnits,
};
use ruhtsjdk::htsjdk::samtools::SAMSequenceDictionary;

fn interval(e: IntervalError) -> Failure {
    Failure(3, e.to_string())
}

pub struct AssemblyRegionTrimmer<'d> {
    assemblyRegionArgs: &'d AssemblyRegionArgumentCollection,
    sequenceDictionary: Option<&'d SAMSequenceDictionary>,
}

/// No variation returns the original region for the left flank, preserving
/// its existing finalization flag and full auxiliary read track.
pub enum Flank<'r, 'a> {
    Original(&'r AssemblyRegion<'a>),
    Trimmed(TrimmedRegion<'a>),
}

pub struct Result<'r, 'a> {
    originalRegion: &'r AssemblyRegion<'a>,
    assemblyRegionPadding: i32,
    spans: Option<(SimpleInterval, SimpleInterval)>,
}

/// Owned trimming geometry retained while assembly and genotyping proceed.
/// Flank reads are still obtained lazily from the original finalized region,
/// preserving the distinction between original flank and realigned center reads.
#[derive(Clone)]
pub struct TrimmingPlan {
    originalSpan: SimpleInterval,
    originalPaddedSpan: SimpleInterval,
    assemblyRegionPadding: i32,
    spans: Option<(SimpleInterval, SimpleInterval)>,
}

impl TrimmingPlan {
    pub fn bind<'r, 'a>(&self, region: &'r AssemblyRegion<'a>) -> HtsResult<Result<'r, 'a>> {
        if region.activeSpan != &self.originalSpan || region.paddedSpan != &self.originalPaddedSpan {
            return Err(exception(
                "java.lang.IllegalArgumentException",
                "Trimming plan must be rebound to its original region spans",
            ));
        }
        Ok(Result {
            originalRegion: region,
            assemblyRegionPadding: self.assemblyRegionPadding,
            spans: self.spans.clone(),
        })
    }
}

impl<'r, 'a> Result<'r, 'a> {
    pub fn toPlan(&self) -> TrimmingPlan {
        TrimmingPlan {
            originalSpan: self.originalRegion.activeSpan.clone(),
            originalPaddedSpan: self.originalRegion.paddedSpan.clone(),
            assemblyRegionPadding: self.assemblyRegionPadding,
            spans: self.spans.clone(),
        }
    }

    fn new(
        region: &'r AssemblyRegion<'a>,
        args: &AssemblyRegionArgumentCollection,
        variantSpan: SimpleInterval,
        paddedSpan: SimpleInterval,
    ) -> HtsResult<Self> {
        if !paddedSpan.contains(Some(&variantSpan)) {
            return Err(exception(
                "java.lang.IllegalArgumentException",
                "the padded span must include the variant span",
            ));
        }
        Ok(Self {
            originalRegion: region,
            assemblyRegionPadding: args.assemblyRegionPadding,
            spans: Some((variantSpan, paddedSpan)),
        })
    }
    pub fn isVariationPresent(&self) -> bool {
        self.spans.is_some()
    }
    pub fn variantSpan(&self) -> Option<&SimpleInterval> {
        self.spans.as_ref().map(|p| &p.0)
    }
    pub fn paddedSpan(&self) -> Option<&SimpleInterval> {
        self.spans.as_ref().map(|p| &p.1)
    }
    pub fn getVariantRegion(&self) -> HtsResult<TrimmedRegion<'a>> {
        let (variant, padded) = self.spans.as_ref().ok_or_else(|| {
            exception(
                "java.lang.IllegalStateException",
                "There is no variation present.",
            )
        })?;
        self.getVariantRegionWithSpans(variant, padded)
    }
    pub fn getVariantRegionWithSpans(
        &self,
        variant: &SimpleInterval,
        padded: &SimpleInterval,
    ) -> HtsResult<TrimmedRegion<'a>> {
        self.originalRegion.trimWithPaddedSpan(variant, padded)
    }
    pub fn nonVariantLeftFlankRegion(&self) -> HtsResult<Option<Flank<'r, 'a>>> {
        let original = self.originalRegion.activeSpan;
        let Some(variant) = self.variantSpan() else {
            return Ok(Some(Flank::Original(self.originalRegion)));
        };
        if original.getStart() >= variant.getStart() {
            return Ok(None);
        }
        let left = SimpleInterval::new(
            Some(original.getContig()),
            original.getStart(),
            variant.getStart() - 1,
        )
        .map_err(interval)?;
        self.originalRegion
            .trim(&left, self.assemblyRegionPadding)
            .map(|r| Some(Flank::Trimmed(r)))
    }
    pub fn nonVariantRightFlankRegion(&self) -> HtsResult<Option<TrimmedRegion<'a>>> {
        let original = self.originalRegion.activeSpan;
        // Unlike the left flank, GATK dereferences variantSpan unconditionally.
        let variant=self.variantSpan().ok_or_else(||exception("java.lang.NullPointerException",
           "Cannot invoke \"org.broadinstitute.hellbender.utils.SimpleInterval.getEnd()\" because \"this.variantSpan\" is null"))?;
        if variant.getEnd() >= original.getEnd() {
            return Ok(None);
        }
        let right = SimpleInterval::new(
            Some(original.getContig()),
            variant.getEnd() + 1,
            original.getEnd(),
        )
        .map_err(interval)?;
        self.originalRegion
            .trim(&right, self.assemblyRegionPadding)
            .map(Some)
    }
}

impl<'d> AssemblyRegionTrimmer<'d> {
    pub fn new(
        assemblyRegionArgs: &'d AssemblyRegionArgumentCollection,
        sequenceDictionary: Option<&'d SAMSequenceDictionary>,
    ) -> HtsResult<Self> {
        assemblyRegionArgs.validate()?;
        Ok(Self {
            assemblyRegionArgs,
            sequenceDictionary,
        })
    }
    fn noVariation<'r, 'a>(&self, region: &'r AssemblyRegion<'a>) -> Result<'r, 'a> {
        Result {
            originalRegion: region,
            assemblyRegionPadding: self.assemblyRegionArgs.assemblyRegionPadding,
            spans: None,
        }
    }
    pub fn trim<'r, 'a>(
        &self,
        region: &'r AssemblyRegion<'a>,
        events: &[Event],
        referenceContext: &mut ReferenceContext,
        window: &SimpleInterval,
    ) -> HtsResult<Result<'r, 'a>> {
        let args = self.assemblyRegionArgs;
        if args.enableLegacyAssemblyRegionTrimming {
            return self.trimLegacy(region, events);
        }
        let span = region.activeSpan;
        let within = events.iter().filter(|e| {
            e.getContig() == span.getContig()
                && e.getStart() <= span.getEnd()
                && e.getEnd() >= span.getStart()
        });
        let (mut minStart, mut maxEnd, mut indel) = (i32::MAX, i32::MIN, false);
        for event in within.clone() {
            minStart = minStart.min(event.getStart());
            maxEnd = maxEnd.max(event.getEnd());
            indel |= event.isIndel();
        }
        if maxEnd == i32::MIN {
            return Ok(self.noVariation(region));
        }
        let variantSpan = SimpleInterval::new(Some(span.getContig()), minStart, maxEnd)
            .and_then(|s| s.intersect(Some(span)))
            .map_err(interval)?;
        // ReferenceContext caches a single window. Avoid a load on SNP-only
        // regions and reuse the same normalized bases for overlapping indels.
        let bases = if indel {
            referenceContext.getBases(window.getContig(), window.getStart(), window.getEnd())?
        } else {
            std::borrow::Cow::Borrowed(&[][..])
        };
        for event in within {
            let mut padding = args.snpPaddingForGenotyping;
            if event.isIndel() {
                padding = args.indelPaddingForGenotyping;
                if let Some(([r, a], unit)) =
                    getNumTandemRepeatUnits(&bases, window.getStart(), event)?
                {
                    padding = args
                        .strPaddingForGenotyping
                        .wrapping_add(r.max(a).wrapping_mul(unit.len() as i32));
                }
            }
            minStart = minStart.min(event.getStart().wrapping_sub(padding).max(1));
            maxEnd = maxEnd.max(event.getEnd().wrapping_add(padding));
        }
        let paddedSpan = SimpleInterval::new(Some(span.getContig()), minStart, maxEnd)
            .and_then(|s| s.intersect(Some(region.paddedSpan)))
            .map_err(interval)?;
        Result::new(region, args, variantSpan, paddedSpan)
    }
    fn expand(&self, span: &SimpleInterval, padding: i32) -> HtsResult<SimpleInterval> {
        let lookup = |name: &str| {
            self.sequenceDictionary
                .and_then(|d| d.getSequence(name))
                .map(|r| r.getSequenceLength())
        };
        with_dictionary::expandWithinContig(
            span,
            padding,
            self.sequenceDictionary
                .map(|_| &lookup as &with_dictionary::SequenceLengthLookup<'_>),
        )
        .map_err(interval)?
        .ok_or_else(|| exception("java.lang.NullPointerException", "null"))
    }
    pub fn trimLegacy<'r, 'a>(
        &self,
        region: &'r AssemblyRegion<'a>,
        events: &[Event],
    ) -> HtsResult<Result<'r, 'a>> {
        let span = region.activeSpan;
        let mut variant: Option<SimpleInterval> = None;
        let mut foundNonSnp = false;
        for event in events {
            let loc =
                SimpleInterval::new(Some(event.getContig()), event.getStart(), event.getEnd())
                    .map_err(interval)?;
            if span.overlaps(Some(&loc)) {
                foundNonSnp |= !event.isSNP();
                variant = Some(if let Some(prior) = variant {
                    prior.spanWith(Some(&loc)).map_err(interval)?
                } else {
                    loc
                });
            }
        }
        let Some(variant) = variant else {
            return Ok(self.noVariation(region));
        };
        let args = self.assemblyRegionArgs;
        let padding = if foundNonSnp {
            args.indelPaddingForGenotyping
        } else {
            args.snpPaddingForGenotyping
        };
        let maximum = self.expand(span, args.maxExtensionIntoRegionPadding)?;
        let ideal = self.expand(&variant, padding)?;
        let finalSpan = maximum
            .intersect(Some(&ideal))
            .and_then(|s| s.mergeWithContiguous(Some(&variant)))
            .map_err(interval)?;
        Result::new(region, args, variant, finalSpan)
    }
}
