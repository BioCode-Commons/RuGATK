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
        self.parseWhere(None, None)
    }
}

impl SAMFormattedContigAlignmentParser<'_> {
    fn parseWhere(
        &self, names: Option<&std::collections::HashSet<&str>>, logger: Option<&dyn Fn(&str)>,
    ) -> HtsResult<Vec<AlignedContig>> {
        let mut slots = HashMap::new();
        let mut groups = Vec::new();
        let mut raw = 0usize;
        let mut distinct = std::collections::HashSet::new();
        for read in self.unfilteredContigAlignments {
            if read.isSecondaryAlignment() && logger.is_none() { continue; }
            let name = read.tryGetReadName().map_err(|e| Failure(3, e.to_string()))?;
            if let Some(wanted) = names {
                if !name.is_some_and(|key| wanted.contains(key)) { continue; }
            }
            if logger.is_some() {
                raw += 1;
                distinct.insert(name);
            }
            if read.isSecondaryAlignment() {
                continue;
            }
            let slot = *slots.entry(name).or_insert_with(|| {
                groups.push(Vec::new());
                groups.len() - 1
            });
            groups[slot].push(read);
        }
        if let Some(log) = logger {
            log(&format!("Processing {raw} raw alignments from {} contigs.", distinct.len()));
        }
        groups.into_iter().map(|reads| {
            AlignedContig::parseReadsAndOptionallySplitGappedAlignments(
                &reads, Args::GAPPED_ALIGNMENT_BREAK_DEFAULT_SENSITIVITY, self.splitGapped,
            )
        }).collect()
    }
}

pub fn createOptimalCoverageAlignmentSetsForContigs(
    records: &[SAMRecord],
    canonical: &rupicard_jdk::java::util::linked_hash_set::LinkedHashSet<&str>,
    tolerance: f64,
    names: Option<&std::collections::HashSet<&str>>,
    logger: Option<&dyn Fn(&str)>,
) -> HtsResult<Vec<crate::sv_fine_tuned_alignments::AssemblyContigWithFineTunedAlignments>> {
    // The initial rank uses intact gapped alignments. Only the selected
    // configurations are eligible for gap splitting and uniqueness filtering.
    let mut input = SAMFormattedContigAlignmentParser::new(records, false).parseWhere(names, logger)?;
    input.retain(AlignedContig::hasGoodMQ);
    if let Some(log) = logger {
        log(&format!("Filtering on MQ left {} contigs.", input.len()));
    }
    let mut output = Vec::new();
    for contig in input {
        output.extend(contig.reconstructContigFromBestConfiguration(canonical, tolerance)?);
    }
    Ok(output)
}
