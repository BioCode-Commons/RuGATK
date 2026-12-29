//! Pass scheduling for a replayable driving source. The walker owns any
//! auxiliary data sources and the read-filter state shared across passes.
#![allow(non_snake_case)]
use crate::{
    counting_variant_filter::CountingVariantFilter,
    failure::{Failure, HtsResult},
    logging_utils::{infoEnabled, LoggingUtils},
    progress_meter::ProgressMeter,
    simple_interval::SimpleInterval,
    variant_walker::native::user,
    variant_walker_base_native::VariantWalkerBase,
};
use ruhtsjdk::htsjdk::{
    samtools::util::LogLevel,
    variant::{
        variantcontext::VariantContext,
        vcf::{VCFFileReader, VCFReader},
    },
};

pub trait MultiplePassVariantWalker {
    fn numberOfPasses(&self) -> i32;
    fn nthPassApply(
        &mut self,
        variant: VariantContext,
        interval: &SimpleInterval,
        n: i32,
    ) -> HtsResult<()>;
    fn afterNthPass(&mut self, n: i32) -> HtsResult<()>;
    fn readFilterSummary(&self) -> String;
}

/// A call starts a new traversal. Implementations retain the open reader,
/// never a materialized list of all the records in the first pass.
pub trait DrivingVariants {
    fn traverseVariants(
        &mut self,
        consume: impl FnMut(VariantContext) -> HtsResult<()>,
    ) -> HtsResult<()>;
}

impl DrivingVariants for VariantWalkerBase {
    fn traverseVariants(
        &mut self,
        consume: impl FnMut(VariantContext) -> HtsResult<()>,
    ) -> HtsResult<()> {
        self.traverse(consume)
    }
}

impl DrivingVariants for VCFFileReader {
    fn traverseVariants(
        &mut self,
        mut consume: impl FnMut(VariantContext) -> HtsResult<()>,
    ) -> HtsResult<()> {
        let mut cursor = self.iterator().map_err(user)?;
        let status = cursor.by_ref().try_for_each(|row| consume(row.map_err(user)?));
        cursor.close();
        status
    }
}

/// Reuse the caller's counting filter and active progress meter. A failed
/// record does not advance the meter or run the end-of-pass callback.
pub fn traverse(
    walker: &mut impl MultiplePassVariantWalker,
    source: &mut impl DrivingVariants,
    filter: &CountingVariantFilter,
    progress: &mut ProgressMeter<'_>,
    owner: &str,
) -> HtsResult<()> {
    let log = |message: std::fmt::Arguments<'_>| {
        LoggingUtils::logDuringParsing(LogLevel::INFO, owner, message)
    };
    let mut n = 0;
    while n < walker.numberOfPasses() {
        if infoEnabled() {
            log(format_args!("Starting pass {n} through the variants"));
        }
        source.traverseVariants(|vc| {
            if !filter.test(&vc) {
                return Ok(());
            }
            let interval = SimpleInterval::new(Some(vc.getContig()), vc.getStart(), vc.getEnd())
                .map_err(|e| Failure(3, e.to_string()))?;
            walker.nthPassApply(vc, &interval, n)?;
            progress.update(|| Ok(Some((interval.getContig().to_owned(), interval.getStart()))))
        })?;
        if infoEnabled() {
            log(format_args!("Finished pass {n} through the variants"));
        }
        walker.afterNthPass(n)?;
        n += 1;
    }
    if infoEnabled() {
        log(format_args!("{}", filter.getSummaryLine()));
        log(format_args!("{}", walker.readFilterSummary()));
    }
    Ok(())
}
