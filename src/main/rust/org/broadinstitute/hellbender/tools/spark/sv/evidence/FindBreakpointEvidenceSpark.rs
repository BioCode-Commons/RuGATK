//! Metadata and high-depth intervals shared with ExtractSVEvidenceSpark.
#![allow(non_snake_case)]
use crate::{
    evidence_target_link::EvidenceTargetLink,
    evidence_target_link_clusterer::EvidenceTargetLinkClusterer,
    breakpoint_density_filter::BreakpointDensityFilter,
    breakpoint_evidence_clusterer::BreakpointEvidenceClusterer,
    partition_crossing_checker::{PartitionBounds, PartitionCrossingChecker},
    sv_breakpoint_evidence::Evidence,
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
                    None => crate::cigar_utils::countAlignedBases(read.getCigar().map_err(user)?),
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

/// The two filter/cluster passes of getIntervalsAndEvidenceTargetLinks.
/// Input targets must be evaluated at the same map-quality cutoff as the
/// ReadClassifier. External evidence is appended to each partition by the caller.
pub fn clusterIntervals(
    partitions: Vec<Vec<Evidence>>,
    bounds: &[PartitionBounds],
    nContigs: i32,
    maxFragmentSize: i32,
    coverage: f32,
    minEvidenceWeightPerCoverage: f64,
    minCoherentEvidenceWeightPerCoverage: f64,
) -> HtsResult<Vec<SVInterval>> {
    if bounds.len() != partitions.len() {
        return Err(Failure(3,"Partition count does not match read metadata.".into()));
    }
    let sentinel = Evidence::new(SVInterval::new(nContigs,1,1)?, 0, false);
    let getFilter = |items, crossing| BreakpointDensityFilter::new(
        items, coverage, minEvidenceWeightPerCoverage, minCoherentEvidenceWeightPerCoverage, crossing,
    );
    let mut collected = Vec::new();
    for (idx, items) in partitions.into_iter().enumerate() {
        let checker = PartitionCrossingChecker::new(idx,bounds,maxFragmentSize)?;
        let nearBoundary = PartitionCrossingChecker::new(idx,bounds,maxFragmentSize.wrapping_mul(2))?;
        let mut clusterer = BreakpointEvidenceClusterer::new(maxFragmentSize,nearBoundary);
        for ev in getFilter(items,checker).chain(std::iter::once(sentinel)) {
            collected.extend(clusterer.apply(ev));
        }
    }
    let mut intervals = Vec::new();
    let mut clusterer = BreakpointEvidenceClusterer::new(maxFragmentSize,PartitionCrossingChecker::default());
    for ev in getFilter(collected,PartitionCrossingChecker::default()).chain(std::iter::once(sentinel)) {
        intervals.extend(clusterer.apply(ev).map(|item| item.getLocation()));
    }
    Ok(intervals)
}

/// The location, evidence type and template come from the same classified read.
/// Unlinked aggregate evidence has neither template nor distal target.
pub struct ClassifiedEvidence<'a> {
    pub evidence: Evidence,
    pub template: Option<&'a str>,
    pub splitRead: bool,
}

pub fn getIntervalsAndEvidenceTargetLinks(
    partitions: Vec<Vec<ClassifiedEvidence<'_>>>,
    bounds: &[PartitionBounds],
    nContigs: i32,
    maxFragmentSize: i32,
    coverage: f32,
    minEvidenceWeightPerCoverage: f64,
    minCoherentEvidenceWeightPerCoverage: f64,
) -> HtsResult<(Vec<SVInterval>, Vec<EvidenceTargetLink>)> {
    let mut links = Vec::new();
    let mut evidence = Vec::with_capacity(partitions.len());
    for items in partitions {
        let mut targets = Vec::new();
        let mut summaries = Vec::with_capacity(items.len());
        for item in items {
            if let Some(pair) = item.evidence.target() {
                let name = item.template.ok_or_else(|| Failure(
                    3, "Unknown evidence type with distal target".into()
                ))?;
                targets.push((pair, item.splitRead, name));
            }
            summaries.push(item.evidence);
        }
        for link in EvidenceTargetLinkClusterer::cluster(targets)? {
            if link.getReadPairs() >= 2 || link.getSplitReads() >= 1 {
                links.push(link.afterCollect()?);
            }
        }
        evidence.push(summaries);
    }
    let intervals = clusterIntervals(
        evidence, bounds, nContigs, maxFragmentSize, coverage,
        minEvidenceWeightPerCoverage, minCoherentEvidenceWeightPerCoverage,
    )?;
    Ok((intervals, links))
}

pub fn writeTargetLinks(
    out: &mut impl Write,
    targetLinkFile: &str,
    dictionary: &SAMSequenceDictionary,
    links: &[EvidenceTargetLink],
) -> HtsResult<()> {
    let failure = |_| Failure(3,format!(
        "org.broadinstitute.hellbender.exceptions.GATKException: Can't write target links to {targetLinkFile}"
    ));
    for link in links {
        writeln!(out,"{}",link.toBedpeString(dictionary)?).map_err(failure)?;
    }
    out.flush().map_err(failure)
}

/// Optional local tracks for the read-evidence pass. Gap files use the
/// original SV half-open convention, unlike features read via a BED codec.
pub struct EvidenceTracks<'a> {
    pub externalEvidenceFile: Option<&'a str>,
    pub externalEvidenceWeight: i32,
    pub externalEvidenceUncertainty: i32,
    pub exclusionIntervalsFile: Option<&'a str>,
    pub exclusionIntervalPadding: i32,
    pub crossContigsToIgnoreFile: Option<&'a str>,
    pub targetLinkFile: Option<&'a str>,
}

impl Default for EvidenceTracks<'_> {
    fn default() -> Self {
        Self {
            externalEvidenceFile: None,
            externalEvidenceWeight: 10,
            externalEvidenceUncertainty: 150,
            exclusionIntervalsFile: None,
            exclusionIntervalPadding: 0,
            crossContigsToIgnoreFile: None,
            targetLinkFile: None,
        }
    }
}

pub fn removeIntervalsNearGaps(
    mut intervals: Vec<SVInterval>,
    minDistanceToGap: i32,
    dictionary: &SAMSequenceDictionary,
    exclusionIntervalsFile: Option<&str>,
) -> HtsResult<Vec<SVInterval>> {
    let Some(path) = exclusionIntervalsFile else { return Ok(intervals) };
    // SortedSet.headSet is exclusive, and tailSet inclusive. Keep gaps
    // separate, including nested intervals, as only neighbors are examined.
    let gaps = crate::sv_file_utils::readIntervalsFile(path, dictionary)?
        .into_iter().collect::<std::collections::BTreeSet<_>>();
    intervals.retain(|&interval| {
        if let Some(gap) = gaps.range(..interval).next_back() {
            if gap.gapLen(interval) < minDistanceToGap { return false; }
        }
        if let Some(gap) = gaps.range(interval..).next() {
            if interval.gapLen(*gap) < minDistanceToGap { return false; }
        }
        true
    });
    Ok(intervals)
}

pub fn readExternalEvidence(
    path: Option<&str>,
    dictionary: &SAMSequenceDictionary,
    bounds: &[PartitionBounds],
    externalEvidenceWeight: i32,
    externalEvidenceUncertainty: i32,
) -> HtsResult<Vec<Vec<Evidence>>> {
    use crate::{
        required_interval_argument_collection::checkIndex,
        sv_breakpoint_evidence::fixedWidthInterval,
        sv_location::SVLocation,
    };
    use ruhtsjdk::htsjdk::{
        io::{HtsPath, IOPath},
        samtools::util::Locatable,
        tribble::{bed::BEDCodec, AbstractFeatureReader, IntervalList::IntervalListCodec},
        variant::vcf::VCFCodec,
    };
    let mut evidenceByPartition = vec![Vec::new(); bounds.len()];
    let Some(raw) = path else { return Ok(evidenceByPartition) };
    let mut partitionBoundaries = Vec::with_capacity(bounds.len()+1);
    for part in bounds {
        partitionBoundaries.push(SVLocation::new(part.firstContigID, part.firstStart));
    }
    partitionBoundaries.push(SVLocation::new(i32::MAX,i32::MAX));
    if partitionBoundaries.windows(2).any(|w| w[0] > w[1]) {
        return Err(Failure(3, "org.broadinstitute.hellbender.exceptions.GATKException: Partition boundaries are not coordinate sorted.".into()));
    }
    let mut prevLocation = SVLocation::new(0,0);
    let mut partitionIdx = 0;
    let external = |loc| Evidence::new(loc,externalEvidenceWeight,false);
    let mut append = |name: &str, start: i32, end: i32| -> HtsResult<()> {
        let id = crate::sv_file_utils::contigId(dictionary, name)
            .ok_or_else(|| user(format!("{raw} contains a contig name not present in the BAM header: {name}")))?;
        let location = SVLocation::new(id,start);
        if prevLocation > location {
            return Err(user(format!("Features in {raw} are not coordinate sorted.")));
        }
        prevLocation = location;
        while partitionIdx < bounds.len() && location >= partitionBoundaries[partitionIdx+1] {
            partitionIdx += 1;
        }
        if partitionIdx >= bounds.len() {
            return Err(Failure(3, "No partition for external evidence.".into()));
        }
        if end.wrapping_sub(start) <= externalEvidenceUncertainty.wrapping_mul(2) {
            evidenceByPartition[partitionIdx].push(external(SVInterval::new(id,start,end)?));
        } else {
            let left = fixedWidthInterval(id,start,externalEvidenceUncertainty)?;
            evidenceByPartition[partitionIdx].push(external(left));
            let right = fixedWidthInterval(id,end,externalEvidenceUncertainty)?;
            let key = right.getStartLocation();
            let mut idx = partitionIdx;
            if key >= partitionBoundaries[idx+1] {
                // Match Arrays.binarySearch, including its choice of the
                // middle occurrence when partition starts coincide.
                let (mut lo, mut hi) = (0, partitionBoundaries.len());
                while lo < hi {
                    let mid = (lo + hi - 1) / 2;
                    match partitionBoundaries[mid].cmp(&key) {
                        std::cmp::Ordering::Less => lo = mid+1,
                        std::cmp::Ordering::Greater => hi = mid,
                        std::cmp::Ordering::Equal => { lo = mid+1; break; }
                    }
                }
                idx = lo.saturating_sub(1);
            }
            evidenceByPartition[idx].push(external(right));
        }
        Ok(())
    };
    let spec = HtsPath::new(raw).map_err(user)?;
    if !spec.toPath().map_err(user)?.try_exists().map_err(user)? {
        return Err(user(format!("Couldn't read file {}. Error was: It doesn't exist.",spec.getURIString())));
    }
    macro_rules! readFeatures {
        ($codec:expr) => {{
            let mut reader = AbstractFeatureReader::getFeatureReaderWithRequirement(
                raw, $codec, false,
            ).map_err(user)?;
            let outcome = (|| -> HtsResult<()> {
                checkIndex(raw, None, reader.hasIndex().map_err(user)?)?;
                for result in reader.iterator().map_err(user)? {
                    let feature = result.map_err(user)?;
                    append(
                        Locatable::getContig(&feature).unwrap_or_default(),
                        feature.getStart(), feature.getEnd(),
                    )?;
                }
                Ok(())
            })();
            let closed = reader.close().map_err(user);
            outcome?;
            closed?;
        }};
    }
    let name = raw.to_ascii_lowercase();
    let kind = name.strip_suffix(".gz").unwrap_or(&name);
    if kind.ends_with(".bed") {
        readFeatures!(BEDCodec::new());
    } else if kind.ends_with(".interval_list") {
        readFeatures!(IntervalListCodec::new());
    } else if kind.ends_with(".vcf") {
        readFeatures!(VCFCodec::new());
    } else {
        return Err(Failure(69,"External evidence requires a local BED, interval_list or VCF file.".into()));
    }
    Ok(evidenceByPartition)
}

/// Results before optional assembly, for a single local input partition.
pub struct EvidenceScanResults {
    pub header: std::sync::Arc<ruhtsjdk::htsjdk::samtools::SAMFileHeader>,
    pub intervals: Vec<SVInterval>,
    pub evidenceTargetLinks: Vec<EvidenceTargetLink>,
}

/// First pass of the original getMappedQNamesSet, stopping after the
/// interval filters. It returns evidence only. No assembly reads are gathered.
pub fn scanEvidence(
    input: &str,
    minEvidenceWeightPerCoverage: f64,
    minCoherentEvidenceWeightPerCoverage: f64,
    tracks: &EvidenceTracks<'_>,
) -> HtsResult<EvidenceScanResults> {
    use crate::{
        extract_sv_evidence_spark::validatePartition,
        sv_read_classifier::ReadClassifier,
    };
    use rupicard_barclay::argparser::command_line_argument_parser::{
        ArgumentSpec, CommandLineArgumentParser,
    };

    for (name, value) in [
        ("minEvidenceWeightPerCoverage", minEvidenceWeightPerCoverage),
        ("minCoherentEvidenceWeightPerCoverage", minCoherentEvidenceWeightPerCoverage),
    ] {
        if !(value > 0.0) {
            return Err(Failure(3, format!(
                "java.lang.IllegalArgumentException: invalid value provided to {name}: {}",
                rupicard_jdk::java::lang::double::toString(value)
            )));
        }
    }
    for (name, value, lower) in [
        ("exclusionIntervalPadding", tracks.exclusionIntervalPadding, 0),
        ("externalEvidenceWeight", tracks.externalEvidenceWeight, 1),
        ("externalEvidenceUncertainty", tracks.externalEvidenceUncertainty, 1),
    ] {
        if value < lower {
            return Err(Failure(3, format!(
                "java.lang.IllegalArgumentException: invalid value provided to {name}: {value}"
            )));
        }
    }
    let specs = [
        ArgumentSpec::new("input","I",false,false).required(),
        ArgumentSpec::new("cross-contigs-to-ignore","",false,false),
    ];
    let parser = CommandLineArgumentParser::new(&specs);
    let mut raw = vec!["--input".to_owned(), input.to_owned()];
    if let Some(file) = tracks.crossContigsToIgnoreFile {
        raw.extend(["--cross-contigs-to-ignore".to_owned(),file.to_owned()]);
    }
    let args = parser.parseArguments(&raw).map_err(|e| Failure(1,e.message))?;
    let context = crate::spark_context_factory::SparkContextFactory::getSparkContext(
        "FindBreakpointEvidenceSpark", &[], "local[1]",
    )?;
    let ctx = GATKSparkTool::initializeInputs(&context, &args, &["WellformedReadFilter"])?;
    validatePartition(&ctx, &args)?;
    let filter = SVReadFilter(Default::default());
    let EvidenceInput { metadata, coverage, reads } = buildMetadata(ctx, &args, &filter)?;
    let bounds = metadata.getAllPartitionBounds();
    let external = readExternalEvidence(
        tracks.externalEvidenceFile, metadata.header.getSequenceDictionary(), &bounds,
        tracks.externalEvidenceWeight, tracks.externalEvidenceUncertainty,
    )?;
    let high = findGenomewideHighCoverageIntervalsToIgnore(&metadata, coverage, &filter, &args)?;
    let mut classifier = ReadClassifier::new(&metadata, &filter, &high);
    let mut partition = Vec::new();
    for item in reads.iter().map(Some).chain(std::iter::once(None)) {
        for observation in classifier.apply(item)? {
            partition.push(ClassifiedEvidence::from(observation));
        }
    }
    // External evidence follows classified reads in the density filter
    // and does not contribute to the read-based links.
    partition.extend(external.into_iter().flatten().map(|evidence| ClassifiedEvidence {
        evidence, template: None, splitRead: false,
    }));
    let (mut intervals,evidenceTargetLinks) = getIntervalsAndEvidenceTargetLinks(
        vec![partition], &bounds,
        metadata.header.getSequenceDictionary().size(), metadata.getMaxMedianFragmentSize(),
        metadata.coverage, minEvidenceWeightPerCoverage, minCoherentEvidenceWeightPerCoverage,
    )?;
    // All evidence has been reduced to coordinates or owned template
    // names. Release the classified reads before writing the target links.
    drop(reads);
    let header = metadata.header;
    // Java emits target links before inspecting the exclusion file. Keep
    // them even if a subsequent interval-file parse fails.
    if let Some(path) = tracks.targetLinkFile {
        writeTargetLinks(
            &mut BufWriter::new(createFile(path)?), path,
            header.getSequenceDictionary(), &evidenceTargetLinks,
        )?;
    }
    if intervals.is_empty() {
        return Ok(EvidenceScanResults {
            header, intervals, evidenceTargetLinks,
        });
    }
    intervals = removeIntervalsNearGaps(
        intervals, tracks.exclusionIntervalPadding, header.getSequenceDictionary(),
        tracks.exclusionIntervalsFile,
    )?;
    intervals.retain(|&interval| !SVReadFilter::containedInRegionToIgnore(interval, &high));
    Ok(EvidenceScanResults { header, intervals, evidenceTargetLinks })
}
