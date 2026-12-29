//! Prepare optional empty intervals before tool startup, then configure the
//! streaming iterator with the caller's header and reference.
#![allow(non_snake_case)]
use super::LocusWalker;
use crate::{
    failure::HtsResult,
    interval_alignment_context_iterator_native::IntervalAlignmentContextIterator,
    locus_walker_context::ContextIterator,
    reference_context_native::ReferenceContext,
    simple_interval::SimpleInterval,
    variant_walker::native::user,
};
use ruhtsjdk::htsjdk::samtools::{SAMFileHeader, SAMSequenceDictionary};
use rupicard_barclay::argparser::command_line_argument_parser::ParsedArguments;

pub(super) struct AlignmentContextIteratorBuilder<'a> {
    intervals: Option<&'a [SimpleInterval]>,
    empty: Option<IntervalAlignmentContextIterator>,
}

impl<'a> AlignmentContextIteratorBuilder<'a> {
    pub(super) fn new(intervals: &'a [SimpleInterval], unmapped: bool) -> Self {
        // Some(empty) denotes an unmapped-only request, whereas None
        // allows traversal of the full dictionary.
        let bounded = !intervals.is_empty() || unmapped;
        Self { intervals: bounded.then_some(intervals), empty: None }
    }

    pub(super) fn setEmitEmptyLoci(
        &mut self, emit: bool, dictionary: &SAMSequenceDictionary,
    ) -> HtsResult<()> {
        self.empty = if emit {
            let requested = if let Some(regions) = self.intervals {
                regions.to_vec()
            } else {
                dictionary.getSequences().iter().map(|sequence| {
                    SimpleInterval::new(sequence.getSequenceName(), 1, sequence.getSequenceLength())
                        .map_err(user)
                }).collect::<HtsResult<Vec<_>>>()?
            };
            Some(IntervalAlignmentContextIterator::new(requested))
        } else {
            None
        };
        Ok(())
    }

    pub(super) fn build<T: LocusWalker>(
        self, args: &ParsedArguments<'_>, header: &SAMFileHeader, reference: Option<ReferenceContext>,
    ) -> HtsResult<ContextIterator<'a>> {
        let mut contexts = ContextIterator::new(
            header, self.intervals, reference, T::needsReadNames(args), None,
        )?;
        if T::NEEDS_READ_GROUPS {
            contexts.enableReadGroups(header);
        }
        contexts.setEmitEmptyLoci(self.empty);
        contexts.setIncludeNs(T::INCLUDE_NS);
        contexts.setPileupCache(T::USE_PILEUP_CACHE);
        contexts.setNeedsMateInformation(T::needsMateInformation(args));
        Ok(contexts)
    }
}
