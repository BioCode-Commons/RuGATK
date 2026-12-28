//! Local partition handling for SAM records already decoded using the input header.
//! Each group retains the order of its raw records. Spark partition traversal
//! is applied before filtering, including groups later discarded by MQ.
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
        Self {
            unfilteredContigAlignments,
            splitGapped,
        }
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
            let name = read
                .tryGetReadName()
                .map_err(|e| Failure(3, e.to_string()))?;
            let slot = *slots.entry(name).or_insert_with(|| {
                groups.push(Vec::new());
                groups.len() - 1
            });
            groups[slot].push(read);
        }
        groups
            .into_iter()
            .map(|reads| {
                AlignedContig::parseReadsAndOptionallySplitGappedAlignments(
                    &reads,
                    Args::GAPPED_ALIGNMENT_BREAK_DEFAULT_SENSITIVITY,
                    self.splitGapped,
                )
            })
            .collect()
    }
}

use crate::sv_fine_tuned_alignments::AssemblyContigWithFineTunedAlignments;
use rupicard_jdk::java::util::linked_hash_set::LinkedHashSet;

/// Local input is decoded against the provided SAM header before this entry
/// point. Spark partitions correspond to groups of complete read names.
pub fn createOptimalCoverageAlignmentSetsForContigs(
    assemblyAlignments: &[SAMRecord],
    canonicalChromosomes: &LinkedHashSet<&str>,
    scoreDiffTolerance: f64,
    toolLogger: impl FnMut(&str),
) -> HtsResult<Vec<AssemblyContigWithFineTunedAlignments>> {
    createOptimalCoverageAlignmentSetsWithOperatorHashes(
        assemblyAlignments,
        canonicalChromosomes,
        scoreDiffTolerance,
        &crate::sv_aligned_contig::DEFAULT_OPERATOR_HASHES,
        toolLogger,
    )
}

pub fn createOptimalCoverageAlignmentSetsWithOperatorHashes(
    assemblyAlignments: &[SAMRecord],
    canonicalChromosomes: &LinkedHashSet<&str>,
    scoreDiffTolerance: f64,
    hashes: &[i32; 9],
    toolLogger: impl FnMut(&str),
) -> HtsResult<Vec<AssemblyContigWithFineTunedAlignments>> {
    createOptimalCoverageAlignmentSetsInPartitions(
        assemblyAlignments,
        canonicalChromosomes,
        scoreDiffTolerance,
        hashes,
        None,
        toolLogger,
    )
}

pub(crate) fn createOptimalCoverageAlignmentSetsInPartitions(
    assemblyAlignments: &[SAMRecord],
    canonicalChromosomes: &LinkedHashSet<&str>,
    scoreDiffTolerance: f64,
    hashes: &[i32; 9],
    partitions: Option<std::num::NonZeroUsize>,
    toolLogger: impl FnMut(&str),
) -> HtsResult<Vec<AssemblyContigWithFineTunedAlignments>> {
    let parsed = convertRawAlignmentsToAlignedContigAndFilterByQuality(
        assemblyAlignments,
        partitions,
        toolLogger,
    )?;
    let mut result = Vec::with_capacity(parsed.len());
    for mut tig in parsed {
        result.extend(tig.reconstructContigWithOperatorHashes(
            canonicalChromosomes,
            scoreDiffTolerance,
            hashes,
        )?);
    }
    Ok(result)
}

fn convertRawAlignmentsToAlignedContigAndFilterByQuality(
    assemblyAlignments: &[SAMRecord],
    partitions: Option<std::num::NonZeroUsize>,
    mut toolLogger: impl FnMut(&str),
) -> HtsResult<Vec<AlignedContig>> {
    let mut distinct = std::collections::HashSet::new();
    for read in assemblyAlignments {
        distinct.insert(
            read.tryGetReadName()
                .map_err(|e| Failure(3, e.to_string()))?,
        );
    }
    toolLogger(&format!(
        "Processing {} raw alignments from {} contigs.",
        assemblyAlignments.len(),
        distinct.len()
    ));
    drop(distinct);
    let mut parsed =
        SAMFormattedContigAlignmentParser::new(assemblyAlignments, false).getAlignedContigs()?;
    if let Some(count) = partitions {
        parsed = crate::spark_sharder::collectGrouped(parsed, count, |tig| {
            rupicard_jdk::java::lang::j_str::JStr::from(tig.getContigName()).hashCode()
        });
    }
    parsed.retain(AlignedContig::hasGoodMQ);
    toolLogger(&format!("Filtering on MQ left {} contigs.", parsed.len()));
    Ok(parsed)
}
