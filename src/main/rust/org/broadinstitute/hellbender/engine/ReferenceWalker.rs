//! ReferenceWalker.java, local reference-only traversal with the default window.
#![allow(non_snake_case)]

use crate::{
    failure::HtsResult, interval_argument_collection_native::IntervalArgumentCollection,
    reference_context_native::ReferenceContext,
};
use ruhtsjdk::htsjdk::io::{HtsPath, IOPath};

pub(crate) trait ReferenceWalker {
    fn initializeFeatures(
        &mut self,
        _reference: &ruhtsjdk::htsjdk::samtools::SAMSequenceDictionary,
    ) -> HtsResult<()> {
        Ok(())
    }
    fn onTraversalStart(&mut self) -> HtsResult<()> {
        Ok(())
    }
    fn apply(&mut self, contig: &str, start: i32, bases: &[u8]) -> HtsResult<()>;
    fn onTraversalSuccess(&mut self) -> HtsResult<()>;
    fn closeTool(&mut self) -> HtsResult<()> {
        Ok(())
    }
}

pub(crate) fn traverse(
    path: &str,
    intervals: &IntervalArgumentCollection<'_>,
    walker: &mut impl ReferenceWalker,
) -> HtsResult<()> {
    traverseWithIntervals(path, walker, |dictionary| intervals.getTraversalParameters(dictionary))
}

pub(crate) fn traverseWithIntervals(
    path: &str,
    walker: &mut impl ReferenceWalker,
    resolve: impl FnOnce(&ruhtsjdk::htsjdk::samtools::SAMSequenceDictionary)
        -> HtsResult<Vec<crate::simple_interval::SimpleInterval>>,
) -> HtsResult<()> {
    let path = HtsPath::new(path).map_err(crate::variant_walker::native::user)?;
    traversePathWithIntervals(path.toPath().map_err(crate::variant_walker::native::user)?, walker, resolve)
}

/// Accept a path already bound by the command parser without rebuilding its URI.
pub(crate) fn traversePathWithIntervals(
    path: &std::path::Path,
    walker: &mut impl ReferenceWalker,
    resolve: impl FnOnce(&ruhtsjdk::htsjdk::samtools::SAMSequenceDictionary)
        -> HtsResult<Vec<crate::simple_interval::SimpleInterval>>,
) -> HtsResult<()> {
    let mut reference = ReferenceContext::new(path)?;
    let result = (|| {
        let dictionary = reference.getSequenceDictionary()?;
        walker.initializeFeatures(dictionary)?;
        let ranges = resolve(dictionary)?;
        walker.onTraversalStart()?;
        for interval in ranges {
            let mut locus = i64::from(interval.getStart());
            let stop = i64::from(interval.getEnd());
            while locus <= stop {
                let bases = reference.sequentialBases(interval.getContig(), locus, stop)?;
                walker.apply(interval.getContig(), locus as i32, bases)?;
                locus += bases.len() as i64;
            }
        }
        walker.onTraversalSuccess()
    })();
    let close = walker.closeTool();
    close.and(result).and(reference.close())
}
