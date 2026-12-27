//! Single-end duplicate candidate. The packed key is consumed by grouping.
#![allow(non_snake_case)]
use super::PairedEnds;
use crate::{
    failure::HtsResult,
    flow_based_read_utils_native::{
        flowSumInRange, getStrandedUnclippedEndForFlow, getStrandedUnclippedStartForFlow,
        hasFlowTags, FLOW_BASED_INSIGNIFICANT_END,
    },
    mark_duplicates_spark_arguments::MarkDuplicatesSparkArgumentCollection,
    reads_key::{getKeyForFragment, KeyForFragment, ReadEnd},
    variant_walker::native::user,
};
use ruhtsjdk::htsjdk::samtools::{SAMFileHeader, SAMRecord};

pub(crate) struct FlowModeFragment<'a> {
    pub(crate) ends: PairedEnds<'a>,
    end: i32,
}
impl<'a> FlowModeFragment<'a> {
    pub(crate) fn new(
        name: &'a str,
        partitionIndex: u32,
        first: &SAMRecord,
        header: &SAMFileHeader,
        mapped: ReadEnd,
        mdArgs: &MarkDuplicatesSparkArgumentCollection,
    ) -> HtsResult<(KeyForFragment, Self)> {
        let args = &mdArgs.flow;
        let tm = first
            .getStringAttribute("tm")
            .map_err(user)?
            .unwrap_or_default();
        let reverse = mapped.reverse;
        let start =
            getStrandedUnclippedStartForFlow(first, header, args, tm, mapped.start, reverse)?;
        let key = getKeyForFragment(
            start,
            reverse,
            i32::from(mapped.index as i16),
            mapped.library,
        );
        let mut end = FLOW_BASED_INSIGNIFICANT_END;
        let mut score = -1;
        if args.significantEnd {
            let other = if reverse {
                first.getUnclippedStart()
            } else {
                first.getUnclippedEnd()
            }
            .map_err(user)?;
            end = getStrandedUnclippedEndForFlow(first, args, tm, other, reverse)?;
            if end != FLOW_BASED_INSIGNIFICANT_END {
                score = if args.qualitySum && hasFlowTags(first)? {
                    // The only consumer is this fragment. Keep the computed score
                    // in PairedEnds instead of mutating a transient SAM attribute.
                    Self::computeFlowDuplicateScore(
                        first,
                        start,
                        end,
                        mapped.start,
                        other,
                        reverse,
                    )?
                } else {
                    mdArgs.duplicatesScoringStrategy.score(first)?
                };
            }
        }
        Ok((
            key,
            Self {
                ends: PairedEnds::new(name, partitionIndex, score, reverse),
                end,
            },
        ))
    }

    fn computeFlowDuplicateScore(
        read: &SAMRecord,
        start: i32,
        end: i32,
        rawStart: i32,
        rawEnd: i32,
        reverse: bool,
    ) -> HtsResult<i16> {
        let (left, right) = if reverse {
            (end.wrapping_sub(rawEnd), rawStart.wrapping_sub(start))
        } else {
            (start.wrapping_sub(rawStart), rawEnd.wrapping_sub(end))
        };
        Ok(
            Self::getFlowSumOfBaseQualities(read, left.max(0) as usize, right.max(0) as usize)?
                .min(i32::from(i16::MAX / 2)) as i16,
        )
    }

    fn getFlowSumOfBaseQualities(read: &SAMRecord, left: usize, right: usize) -> HtsResult<i32> {
        let length = read.getReadBases().unwrap_or_default().len();
        flowSumInRange(read, left, length.saturating_sub(right))
    }

    pub(crate) fn getEnd(&self) -> i32 {
        self.end
    }
}
