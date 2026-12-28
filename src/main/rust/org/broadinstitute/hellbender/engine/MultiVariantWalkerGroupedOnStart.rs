//! Merge reference-ordered sources by contig/start. Most callers group
//! identical starts. CombineGVCFs also exposes the maximum gap and span.
#![allow(non_snake_case)]
use crate::{
    failure::HtsResult,
    multi_variant_data_source_native::{getMergedIteratorFromDataSources, StartIntervals},
    simple_interval::SimpleInterval,
    variant_walker::native::user,
};
use ruhtsjdk::htsjdk::{
    samtools::SAMSequenceDictionary,
    variant::{
        variantcontext::VariantContext,
        vcf::VCFFileReader,
    },
};

#[derive(Clone, Copy)]
pub(crate) struct Grouping {
    distanceToCombineVariants: i32,
    maxCombinedDistance: i32,
    pub referenceWindowPadding: i32,
}

impl Grouping {
    pub(crate) fn new(
        args: &rupicard_barclay::argparser::command_line_argument_parser::ParsedArguments<'_>,
    ) -> HtsResult<Self> {
        Self::withDefaults(args, 0, i32::MAX, 1)
    }

    // Subclasses can override the three Java default methods independently.
    pub(crate) fn withDefaults(
        args: &rupicard_barclay::argparser::command_line_argument_parser::ParsedArguments<'_>,
        distance: i32,
        maxSpan: i32,
        padding: i32,
    ) -> HtsResult<Self> {
        let integer = |key, default| args.get(key).map_or(Ok(default), |raw| {
            crate::apply_bqsr_unique_arguments::integer(key, raw)
        });
        Ok(Self {
            distanceToCombineVariants: integer("combine-variants-distance", distance)?,
            maxCombinedDistance: integer("max-distance", maxSpan)?,
            referenceWindowPadding: integer("ref-padding", padding)?,
        })
    }

    // Keep the signed subtraction order of MultiVariantWalkerGroupedOnStart.apply.
    pub(crate) fn startsNewGroup(&self, first: i32, last: i32, current: i32) -> bool {
        last < current.wrapping_sub(self.distanceToCombineVariants)
            || first < current.wrapping_sub(self.maxCombinedDistance)
    }

    pub(crate) fn spansMultipleStarts(&self) -> bool {
        self.distanceToCombineVariants > 0 && self.maxCombinedDistance > 0
    }
}

pub(crate) fn traverse(
    readers: &mut [VCFFileReader],
    dictionary: &SAMSequenceDictionary,
    intervals: Option<&[SimpleInterval]>,
    startsOnly: bool,
    mut apply: impl FnMut(&[Vec<VariantContext>]) -> HtsResult<()>,
) -> HtsResult<()> {
    traverseWithNext(readers, dictionary, intervals, startsOnly, |group, _| apply(group))
}

// VariantEval needs per-track slices, but the first record in the next
// group may be from any input. Preserve that record through the callback.
pub(crate) fn traverseWithNext(
    readers: &mut [VCFFileReader],
    dictionary: &SAMSequenceDictionary,
    intervals: Option<&[SimpleInterval]>,
    startsOnly: bool,
    mut apply: impl FnMut(&[Vec<VariantContext>], Option<(usize, &VariantContext)>) -> HtsResult<()>,
) -> HtsResult<()> {
    let starts = StartIntervals::new(intervals.filter(|_| startsOnly))?;
    let mut groups: Vec<Vec<VariantContext>> = readers.iter().map(|_| Vec::new()).collect();
    let mut populated = Vec::<usize>::new();
    let (first, additional) = readers.split_first_mut()
        .ok_or_else(|| user("One or more CloseableIterators must be provided."))?;
    getMergedIteratorFromDataSources(
        first, additional, dictionary, intervals.unwrap_or_default(),
        |driver, vc| {
            if !starts.isWithinInterval(&vc) {
                return Ok(());
            }
            if let Some(&firstDriver) = populated.first() {
                let head = &groups[firstDriver][0];
                if head.getStart() != vc.getStart() || head.getContig() != vc.getContig() {
                    apply(&groups, Some((driver, &vc)))?;
                    for index in populated.drain(..) {
                        groups[index].clear();
                    }
                }
            }
            if groups[driver].is_empty() {
                populated.push(driver);
            }
            groups[driver].push(vc);
            Ok(())
        },
    )?;
    if !populated.is_empty() {
        apply(&groups, None)?;
    }
    Ok(())
}
