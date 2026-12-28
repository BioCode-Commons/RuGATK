//! Merge reference-ordered sources by contig/start. Most callers group
//! identical starts. CombineGVCFs also exposes the maximum gap and span.
#![allow(non_snake_case)]
use crate::{failure::HtsResult, simple_interval::SimpleInterval, variant_walker::native::user};
use ruhtsjdk::htsjdk::{
    samtools::SAMSequenceDictionary,
    variant::{
        variantcontext::VariantContext,
        vcf::{VCFFileReader, VCFReader},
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
    let mut groups: Vec<_> = readers.iter().map(|_| Vec::new()).collect();
    let mut previous: Option<&SimpleInterval> = None;
    for i in 0..intervals.map_or(1, <[SimpleInterval]>::len) {
        let range = intervals.map(|s| &s[i]);
        let mut cursors = readers
            .iter_mut()
            .map(|reader| {
                match range {
                    Some(r) => reader.query(r.getContig(), r.getStart(), r.getEnd()),
                    None => reader.iterator(),
                }
                .map_err(user)
            })
            .collect::<HtsResult<Vec<_>>>()?;
        let next =
            |cursor: &mut dyn Iterator<Item = std::io::Result<VariantContext>>| -> HtsResult<_> {
                for item in cursor {
                    let vc = item.map_err(user)?;
                    let contig = vc.getContig();
                    let idx = dictionary.getSequenceIndex(contig);
                    if idx < 0 {
                        return Err(user(format!(
                            "Contig {contig} is not present in the reference dictionary"
                        )));
                    }
                    if startsOnly && range.is_some_and(|r| vc.getStart() < r.getStart()) {
                        continue;
                    }
                    if previous.is_some_and(|r| {
                        r.getContig() == contig
                            && r.getEnd() >= vc.getStart()
                            && r.getStart() <= vc.getEnd()
                    }) {
                        continue;
                    }
                    return Ok(Some(((idx, vc.getStart()), vc)));
                }
                Ok(None)
            };
        let mut current = cursors
            .iter_mut()
            .map(|c| next(c))
            .collect::<HtsResult<Vec<_>>>()?;
        while let Some(key) = current.iter().flatten().map(|(k, _)| *k).min() {
            for ((row, position), cursor) in groups.iter_mut().zip(&mut current).zip(&mut cursors) {
                row.clear();
                while position.as_ref().is_some_and(|(k, _)| *k == key) {
                    let (_, vc) = position.take().ok_or("Missing variant")?;
                    row.push(vc);
                    *position = next(cursor)?;
                }
            }
            apply(&groups)?;
        }
        previous = range;
    }
    Ok(())
}
