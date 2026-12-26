//! Metadata and high-depth intervals shared with ExtractSVEvidenceSpark.
#![allow(non_snake_case)]
use crate::{
    failure::{Failure, HtsResult},
    gatk_spark_tool::{createFile, GATKSparkTool},
    sv_interval::SVInterval,
    sv_interval_coverage_finder::{CandidateCoverageInterval, IntervalCoverageFinder},
    sv_interval_tree::SVIntervalTree,
    sv_read_filter::SVReadFilter,
    sv_read_metadata::ReadMetadata,
    variant_walker::native::user,
};
use ruhtsjdk::htsjdk::samtools::{SAMRecord, SAMSequenceDictionary, SortOrder};
use rupicard_barclay::argparser::command_line_argument_parser::ParsedArguments;
use std::{
    collections::HashSet,
    io::{BufWriter, Write},
};

fn readCrossContigsToIgnoreFile(
    raw: &str,
    dictionary: &SAMSequenceDictionary,
) -> HtsResult<HashSet<i32>> {
    let bytes = crate::extract_original_alignment_records_by_name_spark::readNameFile(raw)?;
    let text = String::from_utf8_lossy(&bytes);
    let mut ids = HashSet::new();
    for line in text.replace("\r\n", "\n").split_terminator(['\r', '\n']) {
        let id = dictionary.getSequenceIndex(line);
        if id < 0 {
            return Err(user(format!(
                "crossContigToIgnoreFile contains an unrecognized contig name: {line}"
            )));
        }
        ids.insert(id);
    }
    Ok(ids)
}

pub(crate) struct EvidenceInput {
    pub(crate) metadata: ReadMetadata,
    pub(crate) coverage: IntervalCoverageFinder,
    pub(crate) reads: Vec<(SAMRecord, i32, i32)>,
}
pub(crate) fn buildMetadata(
    ctx: GATKSparkTool,
    args: &ParsedArguments,
    filter: &SVReadFilter,
) -> HtsResult<EvidenceInput> {
    let header = ctx.reads.as_ref().ok_or("Missing reads")?.sharedHeader();
    if header.getSortOrder() != SortOrder::coordinate {
        return Err(Failure(
            3,
            "java.lang.IllegalStateException: The reads must be coordinate sorted.".into(),
        ));
    }
    let dictionary = header.getSequenceDictionary();
    let ignore = args
        .get("cross-contigs-to-ignore")
        .map(|raw| readCrossContigsToIgnoreFile(raw, dictionary))
        .transpose()?
        .unwrap_or_default();
    let max = filter.0.maxTrackedFragmentLength;
    if max < 0 {
        return Err(Failure(
            3,
            "java.lang.IllegalArgumentException: maxTrackedValue must be non-negative".into(),
        ));
    }
    if max.checked_add(2).is_none() {
        return Err(Failure(
            3,
            format!(
                "java.lang.NegativeArraySizeException: {}",
                max.wrapping_add(2)
            ),
        ));
    }
    let mut coverage = IntervalCoverageFinder::default();
    let mut reads = Vec::new();
    // Fold the two Spark scans into the same BAM traversal. Retain only
    // candidates needed after library statistics and depth are known.
    let metadata = ReadMetadata::withReads(
        ctx,
        filter,
        max as usize,
        ignore.clone(),
        |read, aligned| {
            let contig = header.getSequenceIndex(read.getReferenceName());
            if !SVReadFilter::isMappedToPrimaryContig(&read, contig, &ignore) {
                return Ok(());
            }
            let end = read.getAlignmentEnd().map_err(user)?;
            let length = dictionary
                .getSequenceByIndex(contig)
                .ok_or("Unknown read contig")?
                .getSequenceLength();
            coverage.add(
                SVInterval::new(contig, read.getAlignmentStart(), end.wrapping_add(1))?,
                length,
            )?;
            if read.getFlags() & 0x100 == 0 {
                let aligned = match aligned {
                    Some(n) => n,
                    None => read
                        .getCigar()
                        .map_err(user)?
                        .getCigarElements()
                        .iter()
                        .filter(|e| e.getOperator().isAlignment())
                        .fold(0i32, |n, e| n.wrapping_add(e.getLength())),
                };
                if filter.isEvidence(&read, aligned) {
                    reads.push((read, contig, aligned))
                }
            }
            Ok(())
        },
    )?;
    if let Some(path) = args.get("read-metadata") {
        metadata.writeMetadata(path)?;
    }
    Ok(EvidenceInput {
        metadata,
        coverage,
        reads,
    })
}

fn findHighCoverageSubIntervals(
    coverage: IntervalCoverageFinder,
    minFlank: i32,
    minPeak: i32,
    avgReadLen: i32,
) -> HtsResult<Vec<SVInterval>> {
    let mut windows: Vec<CandidateCoverageInterval> = Vec::new();
    for curr in coverage.getCandidates(minFlank, minPeak)? {
        if let Some(prev) = windows.last_mut() {
            if prev.interval.gapLen(curr.interval) == 0 {
                prev.interval = prev.interval.join(curr.interval);
                prev.containsMaxCoveragePeak |= curr.containsMaxCoveragePeak;
                continue;
            }
        }
        windows.push(curr)
    }
    let mut regions: Vec<SVInterval> = Vec::new();
    for curr in windows
        .into_iter()
        .filter(|v| v.containsMaxCoveragePeak)
        .map(|v| v.interval)
    {
        if let Some(prev) = regions.last_mut() {
            if prev.gapLen(curr) <= avgReadLen {
                *prev = prev.join(curr);
                continue;
            }
        }
        regions.push(curr);
    }
    Ok(regions)
}

pub(crate) fn findGenomewideHighCoverageIntervalsToIgnore(
    metadata: &ReadMetadata,
    coverage: IntervalCoverageFinder,
    filter: &SVReadFilter,
    args: &ParsedArguments,
) -> HtsResult<SVIntervalTree> {
    let minFlank = (filter.0.highDepthCoverageFactor as f32 * metadata.coverage) as i32;
    let minPeak = (filter.0.highDepthCoveragePeakFactor as f32 * metadata.coverage) as i32;
    let regions = findHighCoverageSubIntervals(coverage, minFlank, minPeak, metadata.avgReadLen)?;
    if let Some(path) = args.get("high-coverage-intervals") {
        let mut out = BufWriter::new(createFile(path)?);
        let failure = |_| user(format!("Can't write high coverage intervals file {path}"));
        for interval in &regions {
            let name = metadata
                .header
                .getSequenceDictionary()
                .getSequenceByIndex(interval.contig)
                .and_then(|s| s.getSequenceName())
                .ok_or("Unknown interval contig")?;
            writeln!(out, "{}\t{}\t{}", name, interval.start - 1, interval.end).map_err(failure)?;
        }
        out.flush().map_err(failure)?;
    }
    Ok(SVIntervalTree::fromDisjoint(regions))
}
