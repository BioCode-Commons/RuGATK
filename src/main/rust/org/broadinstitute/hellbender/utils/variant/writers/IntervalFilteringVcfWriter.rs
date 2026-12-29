//! Output filtering uses the final VariantContext, after genotyping and trimming.
#![allow(non_snake_case)]

use crate::{
    failure::{Failure, HtsResult},
    simple_interval::SimpleInterval,
    variant_locus_walker_native::Location,
};
use ruhtsjdk::htsjdk::{
    samtools::util::{Locatable, OverlapDetector},
    variant::{
        variantcontext::{writer::VariantContextWriter, VariantContext},
        vcf::VCFHeader,
    },
};
use std::{
    io,
    sync::atomic::{AtomicI32, Ordering},
};

#[derive(Clone, Copy, PartialEq, Eq)]
pub(crate) enum Mode {
    StartsIn,
    EndsIn,
    Overlaps,
    Contained,
    Anywhere,
}

impl Mode {
    pub(crate) fn from_argument(value: &str) -> HtsResult<Self> {
        match value {
            "STARTS_IN" => Ok(Self::StartsIn),
            "ENDS_IN" => Ok(Self::EndsIn),
            "OVERLAPS" => Ok(Self::Overlaps),
            "CONTAINED" => Ok(Self::Contained),
            "ANYWHERE" => Ok(Self::Anywhere),
            _ => Err(Failure(1, format!(
                "Argument variant-output-filtering has a bad value: {value}. '{value}' is not a valid value for Mode. Allowed values are STARTS_IN (starts within any of the given intervals)\n\
                 ENDS_IN (ends within any of the given intervals)\n\
                 OVERLAPS (overlaps any of the given intervals)\n\
                 CONTAINED (contained completely within a contiguous block of intervals without overlap)\n\
                 ANYWHERE (no filtering)"
            ))),
        }
    }

    fn getName(self) -> &'static str {
        match self {
            Self::StartsIn => "STARTS_IN",
            Self::EndsIn => "ENDS_IN",
            Self::Overlaps => "OVERLAPS",
            Self::Contained => "CONTAINED",
            Self::Anywhere => "ANYWHERE",
        }
    }

    fn test(self, detector: &OverlapDetector<Location<'_>>, query: &VariantContext) -> bool {
        let point = |p| Location { contig: query.getContig(), start: p, end: p };
        match self {
            Self::StartsIn => detector.overlapsAny(&point(query.getStart())),
            Self::EndsIn => detector.overlapsAny(&point(query.getEnd())),
            Self::Overlaps => detector.overlapsAny(query),
            // Two adjacent intervals may be separate under OVERLAPPING_ONLY.
            // One individual interval must contain the complete call.
            Self::Contained => detector.getOverlaps(query).iter().any(|x| x.contains(Some(query))),
            Self::Anywhere => true,
        }
    }
}

pub(crate) fn detector(intervals: &[SimpleInterval]) -> HtsResult<OverlapDetector<Location<'_>>> {
    let sites = intervals.iter().map(|i| Location {
        contig: i.getContig(),
        start: i.getStart(),
        end: i.getEnd(),
    }).collect::<Vec<_>>();
    OverlapDetector::create(&sites).map_err(|err| Failure(3, err.to_string()))
}

// The original class accumulates this diagnostic counter across writers.
static FILTERED_COUNT: AtomicI32 = AtomicI32::new(0);

pub(crate) struct IntervalFilteringVcfWriter<'a> {
    underlyingWriter: &'a mut dyn VariantContextWriter,
    detector: OverlapDetector<Location<'a>>,
    mode: Mode,
    logInfo: bool,
}

impl<'a> IntervalFilteringVcfWriter<'a> {
    pub(crate) fn new(
        underlyingWriter: &'a mut dyn VariantContextWriter,
        intervals: &'a [SimpleInterval],
        mode: Mode,
        logInfo: bool,
    ) -> HtsResult<Self> {
        if intervals.is_empty() {
            return Err(Failure(3, "java.lang.IllegalArgumentException: The collection is empty: collection must not be null or empty.".into()));
        }
        Ok(Self { underlyingWriter, detector: detector(intervals)?, mode, logInfo })
    }
}

impl VariantContextWriter for IntervalFilteringVcfWriter<'_> {
    fn writeHeader(&mut self, header: &VCFHeader) -> io::Result<()> {
        self.underlyingWriter.writeHeader(header)
    }

    fn setHeader(&mut self, header: &VCFHeader) -> io::Result<()> {
        self.underlyingWriter.setHeader(header)
    }

    fn close(&mut self) -> io::Result<()> {
        let count = FILTERED_COUNT.load(Ordering::Relaxed);
        if self.logInfo && count > 0 {
            eprintln!("Removed {count} variants from the output according to '{}' variant interval filtering rule.", self.mode.getName());
        }
        self.underlyingWriter.close()
    }

    fn checkError(&self) -> bool {
        self.underlyingWriter.checkError()
    }

    fn add(&mut self, vc: VariantContext) -> io::Result<()> {
        if self.mode.test(&self.detector, &vc) {
            self.underlyingWriter.add(vc)
        } else {
            FILTERED_COUNT.fetch_add(1, Ordering::Relaxed);
            Ok(())
        }
    }
}
