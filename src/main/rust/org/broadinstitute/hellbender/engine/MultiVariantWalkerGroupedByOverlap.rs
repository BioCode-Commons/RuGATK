//! Collect overlapping driving variants in GATK 4.7.0.0 traversal order.
#![allow(non_snake_case)]
use crate::{
    command_line_program_native::warnEnabled,
    failure::HtsResult,
    multi_variant_data_source_native::describe,
    multi_variant_walker_native::MultiVariantWalker,
    progress_meter::ProgressMeter,
    queryname_sam::exception,
    simple_interval::SimpleInterval,
    variant_walker_base_native::enabled,
};
use ruhtsjdk::htsjdk::variant::variantcontext::{Allele, VariantContext};
use rupicard_barclay::argparser::command_line_argument_parser::ParsedArguments;
use std::{ops::Deref, rc::Rc};

pub(crate) struct NamedVariant {
    pub source: Rc<str>,
    pub variant: VariantContext,
}
impl Deref for NamedVariant {
    type Target = VariantContext;
    fn deref(&self) -> &VariantContext {
        &self.variant
    }
}

pub(crate) struct MultiVariantWalkerGroupedByOverlap {
    currentVariants: Vec<NamedVariant>,
    lastCurrentVariantEnd: i32,
    referenceWindowPadding: i32,
    hasReference: bool,
    ignoreReferenceBlocks: bool,
    intervals: StartIntervals,
}
impl MultiVariantWalkerGroupedByOverlap {
    pub(crate) fn beforeTraverse(
        args: &ParsedArguments<'_>,
        inputs: &MultiVariantWalker,
        referenceWindowPadding: i32,
        hasReference: bool,
    ) -> HtsResult<Self> {
        Ok(Self {
            referenceWindowPadding,
            hasReference,
            currentVariants: Vec::new(),
            lastCurrentVariantEnd: 0,
            ignoreReferenceBlocks: enabled(args, "ignore-reference-blocks", false),
            intervals: StartIntervals::beforeTraverse(args, inputs.getTraversalIntervals())?,
        })
    }

    fn apply(&self, apply: &mut impl FnMut(&[NamedVariant]) -> HtsResult<()>) -> HtsResult<()> {
        // VCFComparator never reads the reference bases. Still validate the
        // window at group delivery, including the final, unwrapped group.
        if self.referenceWindowPadding < 0 {
            return Err(exception(
                "org.broadinstitute.hellbender.exceptions.GATKException",
                "Reference window starts after the current interval",
            ));
        }
        // ReferenceContext.setWindow is windowless for zero padding. It
        // otherwise asks the reference for the contig length, even when
        // there is a master dictionary for resolving traversal intervals.
        if self.referenceWindowPadding != 0 && !self.hasReference {
            return Err(exception(
                "java.lang.NullPointerException",
                r#"Cannot invoke "org.broadinstitute.hellbender.engine.ReferenceDataSource.getSequenceDictionary()" because "this.dataSource" is null"#,
            ));
        }
        apply(&self.currentVariants)
    }

    fn isWithinInterval(&self, vc: &VariantContext) -> bool {
        self.intervals.isWithinInterval(vc)
    }

    pub(crate) fn traverse(
        mut self,
        inputs: &mut MultiVariantWalker,
        meter: &mut ProgressMeter<'_>,
        mut apply: impl FnMut(&[NamedVariant]) -> HtsResult<()>,
    ) -> HtsResult<()> {
        let names = inputs
            .drivingNames()
            .iter()
            .map(|s| Rc::<str>::from(s.as_str()))
            .collect::<Vec<_>>();
        inputs.traverseNamedRecords(|index, src, vc| {
            if !self.isWithinInterval(&vc)
                || (self.ignoreReferenceBlocks && vc.getAlternateAlleles()==[Allele::NON_REF_ALLELE])
            {
                // MultiVariantWalker increments its counter after every
                // successful callback, including a skipped input record.
                return meter.update(|| Ok(Some((vc.getContig().to_owned(), vc.getStart()))));
            }
            // The distance arguments do not expand the overlap group in 4.7.
            if self.currentVariants.first().is_some_and(|first| {
                first.getContig() != vc.getContig() || vc.getStart() > self.lastCurrentVariantEnd
            }) {
                // MultiVariantWalker wraps failures at the incoming variant,
                // unlike the final group delivered by afterTraverse.
                self.apply(&mut apply).map_err(|err| {
                    let cause = match (err.0, &err.1) {
                        (2, msg) if msg.starts_with("Bad input: ") => {
                            format!("org.broadinstitute.hellbender.exceptions.UserException$BadInput: {msg}")
                        }
                        (2, msg) => format!("org.broadinstitute.hellbender.exceptions.UserException: {msg}"),
                        _ => err.1,
                    };
                    exception(
                        "org.broadinstitute.hellbender.exceptions.GATKException",
                        format!("Exception thrown at {}:{} {}\nCaused by: {cause}",
                            vc.getContig(), vc.getStart(), describe(&vc, src))
                    )
                })?;
                self.currentVariants.clear();
            }
            self.lastCurrentVariantEnd = if self.currentVariants.is_empty() {
                vc.getEnd()
            } else {
                self.lastCurrentVariantEnd.max(vc.getEnd())
            };
            // The merge already supplies the exact input index. Do not
            // re-scan the source names while buffering every record.
            let source = Rc::clone(&names[index]);
            self.currentVariants.push(NamedVariant { source, variant:vc });
            // Only materialize the label at the meter's time-check boundary.
            meter.update(|| Ok(self.currentVariants.last()
                .map(|record| (record.getContig().to_owned(), record.getStart()))))
        })?;
        self.afterTraverse(apply)
    }

    fn afterTraverse(
        &self,
        mut apply: impl FnMut(&[NamedVariant]) -> HtsResult<()>,
    ) -> HtsResult<()> {
        if self.currentVariants.is_empty() {
            if warnEnabled() {
                eprintln!("WARN  MultiVariantWalkerGroupedByOverlap - Error: The requested interval contained no data in source VCF files");
            }
            Ok(())
        } else {
            self.apply(&mut apply)
        }
    }
}

mod bounds {
    use super::*;
    use crate::variant_walker_base_native::internal;
    use ruhtsjdk::htsjdk::samtools::util::{Locatable, OverlapDetector};
// Borrow contig names for the detector's input and one-base lookups.
// The detector owns its index and retains only integer identifiers.
struct Span<'a> {
    contig: &'a str,
    start: i32,
    end: i32,
}

impl Locatable for Span<'_> {
    fn getContig(&self) -> Option<&str> { Some(self.contig) }
    fn getStart(&self) -> i32 { self.start }
    fn getEnd(&self) -> i32 { self.end }
}

/// Shared by MultiVariantWalkerGroupedByOverlap and GroupedOnStart.
pub(crate) struct StartIntervals(Option<OverlapDetector<usize>>);

impl StartIntervals {
    pub(crate) fn new(intervals: Option<&[SimpleInterval]>) -> HtsResult<Self> {
        let Some(intervals) = intervals else { return Ok(Self(None)) };
        let mut detector = OverlapDetector::new(0, 0);
        for (id, interval) in intervals.iter().enumerate() {
            let span = Span {
                contig: interval.getContig(),
                start: interval.getStart(),
                end: interval.getEnd(),
            };
            detector.addLhs(id, &span).map_err(internal)?;
        }
        Ok(Self(Some(detector)))
    }

    pub(crate) fn contains(&self, contig: &str, start: i32) -> bool {
        self.0.as_ref().is_none_or(|detector| {
            detector.overlapsAny(&Span { contig, start, end: start })
        })
    }

    pub(crate) fn isWithinInterval(&self, vc: &VariantContext) -> bool {
        self.contains(vc.getContig(), vc.getStart())
    }
}

impl StartIntervals {
    pub(crate) fn beforeTraverse(
        args: &ParsedArguments<'_>,
        intervals: &[SimpleInterval],
    ) -> HtsResult<Self> {
        // GATKTool.hasUserSuppliedIntervals() checks for null. When a
        // supplied bound has no mapped intervals, the detector is empty.
        let supplied = !intervals.is_empty() || !args.values("intervals").is_empty()
            || !args.values("exclude-intervals").is_empty();
        let startsOnly = enabled(args, "ignore-variants-starting-outside-interval", false);
        Self::new((startsOnly && supplied).then_some(intervals))
    }
}

}
pub(crate) use bounds::StartIntervals;
