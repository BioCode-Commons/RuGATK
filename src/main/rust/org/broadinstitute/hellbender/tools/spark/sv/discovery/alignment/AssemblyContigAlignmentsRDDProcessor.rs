//! Local partition handling for SAM records already decoded using the input header.
//! A group retains the encounter order of its records. The Spark order between
//! different read names is unspecified and must not be used for rank or scoring.
#![allow(non_snake_case)]
use crate::{
    failure::{Failure, HtsResult},
    structural_variation_discovery_arguments::DiscoverVariantsFromContigAlignmentsArgumentCollection as Args,
    sv_aligned_contig::AlignedContig,
    sv_aligned_contig_generator::AlignedContigGenerator,
};
use ruhtsjdk::htsjdk::samtools::SAMRecord;
use std::collections::HashMap;

pub struct SAMFormattedContigAlignmentParser<'r> {
    unfilteredContigAlignments: &'r [SAMRecord],
    splitGapped: bool,
}

impl<'r> SAMFormattedContigAlignmentParser<'r> {
    pub fn new(unfilteredContigAlignments: &'r [SAMRecord], splitGapped: bool) -> Self {
        Self { unfilteredContigAlignments, splitGapped }
    }
}

impl AlignedContigGenerator for SAMFormattedContigAlignmentParser<'_> {
    fn getAlignedContigs(&self) -> HtsResult<Vec<AlignedContig>> {
        let mut slots = HashMap::new();
        let mut groups = Vec::new();
        for read in self.unfilteredContigAlignments {
            if read.isSecondaryAlignment() {
                continue;
            }
            let name = read.tryGetReadName().map_err(|e| Failure(3, e.to_string()))?;
            let slot = *slots.entry(name).or_insert_with(|| {
                groups.push(Vec::new());
                groups.len() - 1
            });
            groups[slot].push(read);
        }
        groups.into_iter().map(|reads| {
            AlignedContig::parseReadsAndOptionallySplitGappedAlignments(
                &reads, Args::GAPPED_ALIGNMENT_BREAK_DEFAULT_SENSITIVITY, self.splitGapped,
            )
        }).collect()
    }
}
