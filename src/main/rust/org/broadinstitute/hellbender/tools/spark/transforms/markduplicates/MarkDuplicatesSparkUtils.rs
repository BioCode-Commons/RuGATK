//! Fragment and pair grouping and selection for MarkDuplicatesSpark.
#![allow(non_snake_case)]
use crate::{
    failure::{Failure, HtsResult},
    variant_walker::native::user,
};
use crate::{
    mark_duplicates_spark_arguments::MarkDuplicatesSparkArgumentCollection,
    mark_duplicates_spark::{NO_OPTICAL_MARKER, OPTICAL_DUPLICATE_MARKER},
    mark_duplicates_spark_record::{
        EmptyFragment, FlowModeFragment, Fragment, MarkDuplicatesSparkRecord, Pair, PairedEnds, Passthrough,
    },
    read_walker_native::mapped,
    reads_key::{KeyForFragment, KeyForPair, ReadEnd},
};
use ruhtsjdk::htsjdk::samtools::{SAMFileHeader, SAMRecord, SAMTag};
use rupicard_core::picard::sam::{
    markduplicates::util::{optical_duplicate_finder::OpticalDuplicateFinder, read_ends::ReadEnds},
    util::physical_location::PhysicalLocation,
};
use std::cmp::Ordering;
use std::collections::HashMap;

use crate::gatk_duplication_metrics::GATKDuplicationMetrics;
pub(crate) use crate::library_id_generator::UNKNOWN_LIBRARY;

pub(crate) fn generateMetrics<'a>(
    header: &'a SAMFileHeader,
    read: &SAMRecord,
    optical: i32,
    metrics: &mut HashMap<&'a str, GATKDuplicationMetrics>,
) -> HtsResult<()> {
    let group = read.getStringAttribute(SAMTag::RG).map_err(user)?;
    let library = crate::library_id_generator::getLibraryName(header, group);
    metrics
        .entry(library)
        .or_default()
        .updateMetrics(read, optical);
    Ok(())
}

pub(crate) fn saveMetricsRDD(
    header: &SAMFileHeader,
    nonEmpty: HashMap<&str, GATKDuplicationMetrics>,
    headers: [String; 2],
    path: &str,
) -> HtsResult<()> {
    use ruhtsjdk::htsjdk::samtools::metrics::{MetricsFile, StringHeader};
    let mut result = MetricsFile::<f64>::new();
    for text in headers {
        result.addHeader(StringHeader::withValue(&text).map_err(|e| Failure(3, e.to_string()))?);
    }
    let single = if nonEmpty.len() == 1 {
        nonEmpty.keys().copied().next()
    } else {
        None
    };
    let mut all = crate::library_id_generator::getMetricsByLibraryMap(header);
    all.extend(nonEmpty.into_iter().map(|(k, v)| (k.to_owned(), v)));
    let mut sorted = all.into_iter().collect::<Vec<_>>();
    sorted.sort_by(|(a, _), (b, _)| a.encode_utf16().cmp(b.encode_utf16()));
    for (name, mut metrics) in sorted {
        result.addMetric(metrics.fields(&name)?);
        if single == Some(name.as_str()) {
            result.setHistogram(metrics.0.calculateRoiHistogram());
        }
    }
    crate::metrics_utils::saveMetrics(&result, path)
}

pub(crate) fn getLibraryForRead<'a>(
    read: &SAMRecord,
    header: &'a SAMFileHeader,
    defaultLibrary: &'a str,
) -> HtsResult<&'a str> {
    let id = read
        .getStringAttribute(SAMTag::RG)
        .map_err(user)?
        .ok_or_else(|| {
            user(format!(
                "Read {} is missing the read group (RG) tag, which is required by the GATK.",
                read.getReadName().unwrap_or("null")
            ))
        })?;
    let group=header.getReadGroup(id).ok_or_else(||user(format!(
        "Read {} contains an (RG) tag with the group {id} which is not found in the file header.", read.getReadName().unwrap_or("null"))))?;
    Ok(group.getLibrary().unwrap_or(defaultLibrary))
}

pub(crate) fn constructLibraryIndex(header: &SAMFileHeader) -> HtsResult<HashMap<&str, i8>> {
    let mut libraries = HashMap::new();
    for group in header.getReadGroups() {
        let index = libraries.len();
        libraries
            .entry(group.getLibrary().unwrap_or(UNKNOWN_LIBRARY))
            .or_insert(index as i8);
    }
    if libraries.len() > 255 {
        return Err(Failure(3,format!("org.broadinstitute.hellbender.exceptions.GATKException: Detected too many read libraries among read groups header, currently MarkDuplicatesSpark only supports up to 256 unique readgroup libraries but {} were found",libraries.len())));
    }
    // The stream uses Byte::byteValue and then List.get(idx). Java sign
    // extends the byte argument to int when calling get.
    if libraries.len() > 128 {
        return Err(Failure(
            3,
            format!(
                "java.lang.IndexOutOfBoundsException: Index -128 out of bounds for length {}",
                libraries.len()
            ),
        ));
    }
    Ok(libraries)
}

fn getHeaderReadGroupIndexMap(header: &SAMFileHeader) -> HtsResult<HashMap<&str, i16>> {
    let groups = header.getReadGroups();
    if groups.is_empty() {
        return Err(user("Bad input: Sam file header missing Read Group fields. MarkDuplicatesSpark currently requires reads to be labeled with read group tags, please add read groups tags to your reads"));
    }
    if groups.len() > 65535 {
        return Err(Failure(3,format!("org.broadinstitute.hellbender.exceptions.GATKException: Detected too many read groups in the header, currently MarkDuplicatesSpark only supports up to 65535 unique readgroup IDs but {} were found",groups.len())));
    }
    if groups.len() > 32768 {
        return Err(Failure(
            3,
            format!(
                "java.lang.IndexOutOfBoundsException: Index -32768 out of bounds for length {}",
                groups.len()
            ),
        ));
    }
    groups
        .iter()
        .enumerate()
        .map(|(k, g)| Ok((g.getId().ok_or("Missing read group ID")?, k as i16)))
        .collect()
}

pub(crate) fn readHasMappedMate(read: &SAMRecord) -> bool {
    read.getReadPairedFlag()
        && read.getFlags() & 8 == 0
        && read.getMateReferenceName() != "*"
        && read.getMateAlignmentStart() != 0
}

#[derive(Default)]
struct Groups<'a> {
    // Only the presence of an empty fragment is needed by splitByType.
    fragments: HashMap<KeyForFragment, Option<Vec<PairedEnds<'a>>>>,
    flow: HashMap<KeyForFragment, Vec<FlowModeFragment<'a>>>,
    pairs: HashMap<KeyForPair, Vec<Pair<'a>>>,
    passthrough: Vec<Passthrough<'a>>,
}
impl<'a> Groups<'a> {
    fn splitByType(&mut self, record: MarkDuplicatesSparkRecord<'a>) {
        use MarkDuplicatesSparkRecord as R;
        match record {
            R::EmptyFragment(fragment) => {
                self.fragments.insert(fragment.key, None);
            }
            R::Fragment(fragment) => {
                if let Some(group) = self
                    .fragments
                    .entry(fragment.key)
                    .or_insert_with(|| Some(Vec::new()))
                {
                    group.push(fragment.ends);
                }
            }
            R::FlowModeFragment(key, fragment) => self.flow.entry(key).or_default().push(fragment),
            R::Pair(pair) => self.pairs.entry(pair.key).or_default().push(pair),
            R::Passthrough(record) => self.passthrough.push(record),
        }
    }
}

fn scoreOrder(a: &PairedEnds, b: &PairedEnds) -> Ordering {
    // Comparator.comparing(getScore).thenComparing(location.reversed()).
    // Prefer the reverse strand, then lower signed locations and Java names.
    a.getScore()
        .cmp(&b.getScore())
        .then_with(|| a.isRead1ReverseStrand().cmp(&b.isRead1ReverseStrand()))
        .then_with(|| b.location.getTile().cmp(&a.location.getTile()))
        .then_with(|| b.location.getX().cmp(&a.location.getX()))
        .then_with(|| b.location.getY().cmp(&a.location.getY()))
        .then_with(|| b.name.encode_utf16().cmp(a.name.encode_utf16()))
}

fn best<'a, 'name: 'a>(
    items: impl Iterator<Item = &'a mut PairedEnds<'name>>,
    finder: &mut OpticalDuplicateFinder,
) -> HtsResult<usize> {
    let mut winner: Option<(usize, &PairedEnds)> = None;
    for (k, item) in items.enumerate() {
        finder
            .parser
            .addLocationInformation(item.name, &mut item.location)
            .map_err(|e| Failure(3, e.to_string()))?;
        if winner
            .as_ref()
            .is_none_or(|(_, current)| scoreOrder(item, current).is_gt())
        {
            winner = Some((k, item));
        }
    }
    Ok(winner.ok_or("Empty duplicate group")?.0)
}

// KnownIndexPartitioner sends a winning read name back to the input
// partition. Duplicate-name detection happens within that partition.
type Partition = HashMap<String, i32>;

fn put(result: &mut [Partition], partitionIndex: usize, name: &str, count: i32) -> HtsResult<()> {
    if result[partitionIndex].insert(name.to_owned(), count).is_some() {
        return Err(Failure(3,format!("org.broadinstitute.hellbender.exceptions.GATKException: Detected multiple mark duplicate records objects corresponding to read with name '{name}', this could be the result of the file sort order being incorrect or that a previous tool has let readnames span multiple partitions")));
    }
    Ok(())
}

fn countOpticalDuplicates(
    pairs: &[Pair],
    best: usize,
    orientation: Option<i8>,
    finder: &OpticalDuplicateFinder,
    mark: bool,
    result: &mut [Partition],
) -> HtsResult<i32> {
    let selected = || {
        pairs
            .iter()
            .filter(|p| orientation.is_none_or(|o| o == p.getOrientationForOpticalDuplicates()))
    };
    let locations = selected()
        .map(|p| &p.ends.location as &dyn PhysicalLocation)
        .collect::<Vec<_>>();
    let flags = finder
        .findOpticalDuplicates(&locations, Some(&pairs[best].ends.location))
        .map_err(|e| Failure(3, e.to_string()))?;
    let mut count = 0;
    for (p, duplicate) in selected().zip(flags) {
        if duplicate {
            count += 1;
            if mark {
                put(result, p.ends.getPartitionIndex(), p.ends.name, OPTICAL_DUPLICATE_MARKER)?;
            }
        }
    }
    Ok(count)
}

fn handlePairs(
    pairs: &mut [Pair],
    finder: &mut OpticalDuplicateFinder,
    mark: bool,
    result: &mut [Partition],
) -> HtsResult<()> {
    if pairs.len() == 1 {
        return put(result, pairs[0].ends.getPartitionIndex(), pairs[0].ends.name, 0);
    }
    let winner = best(pairs.iter_mut().map(|p| &mut p.ends), finder)?;
    let has = |orientation| {
        pairs
            .iter()
            .any(|p| p.getOrientationForOpticalDuplicates() == orientation)
    };
    let count = if has(ReadEnds::FR) && has(ReadEnds::RF) {
        countOpticalDuplicates(pairs, winner, Some(ReadEnds::FR), finder, mark, result)?
            + countOpticalDuplicates(pairs, winner, Some(ReadEnds::RF), finder, mark, result)?
    } else {
        countOpticalDuplicates(pairs, winner, None, finder, mark, result)?
    };
    put(result, pairs[winner].ends.getPartitionIndex(), pairs[winner].ends.name, count)
}

fn handlePassthroughs(records: Vec<Passthrough>, result: &mut [Partition]) -> HtsResult<()> {
    for record in records {
        put(result, record.getPartitionIndex(), record.getName(), NO_OPTICAL_MARKER)?;
    }
    Ok(())
}

fn handleFragmentsWithEndPosition(
    group: &mut [FlowModeFragment],
    finder: &mut OpticalDuplicateFinder,
    result: &mut [Partition],
    uncertainty: i32,
) -> HtsResult<()> {
    use crate::flow_based_read_utils_native::FLOW_BASED_INSIGNIFICANT_END;
    if group.len() == 1 {
        let item = &group[0].ends;
        return put(result, item.getPartitionIndex(), item.name, 0);
    }
    group.sort_by_key(|item| item.getEnd());
    let mut first = 0;
    let (mut min, mut max) = (0, 0);
    // A matching end extends the current range. An unknown end joins the
    // current group without setting bounds. Preserve zero as the sentinel.
    for i in 0..group.len() {
        let end = group[i].getEnd();
        if end == FLOW_BASED_INSIGNIFICANT_END {
            continue;
        }
        let low = end.wrapping_sub(uncertainty);
        let high = end.wrapping_add(uncertainty);
        if min != 0 && end >= min && end <= max {
            min = min.min(low);
            max = max.max(high);
            continue;
        }
        if min != 0 {
            emitFlowWinner(&mut group[first..i], finder, result)?;
            first = i;
        }
        min = low;
        max = high;
    }
    emitFlowWinner(&mut group[first..], finder, result)
}

fn emitFlowWinner(
    group: &mut [FlowModeFragment],
    finder: &mut OpticalDuplicateFinder,
    result: &mut [Partition],
) -> HtsResult<()> {
    let index = best(group.iter_mut().map(|item| &mut item.ends), finder)?;
    let winner = &group[index].ends;
    put(result, winner.getPartitionIndex(), winner.name, NO_OPTICAL_MARKER)
}

fn markDuplicateRecords(
    mdArgs: &MarkDuplicatesSparkArgumentCollection,
    groups: Groups,
    numPartitions: usize,
    finder: &mut OpticalDuplicateFinder,
    markOptical: bool,
) -> HtsResult<Vec<Partition>> {
    let mut result = vec![Partition::new(); numPartitions];
    for (key, mut fragments) in groups.flow {
        if matches!(groups.fragments.get(&key), Some(None)) {
            continue;
        }
        if mdArgs.flow.significantEnd {
            handleFragmentsWithEndPosition(&mut fragments, finder, &mut result, mdArgs.flow.uncertainty)?;
        } else {
            emitFlowWinner(&mut fragments, finder, &mut result)?;
        }
    }
    for mut fragments in groups.fragments.into_values().flatten() {
        let winner = best(fragments.iter_mut(), finder)?;
        put(&mut result, fragments[winner].getPartitionIndex(), fragments[winner].name, NO_OPTICAL_MARKER)?;
    }
    for mut pairs in groups.pairs.into_values() {
        handlePairs(&mut pairs, finder, markOptical, &mut result)?;
    }
    handlePassthroughs(groups.passthrough, &mut result)?;
    Ok(result)
}

pub(crate) fn transformToDuplicateNames(
    header: &SAMFileHeader,
    mdArgs: &MarkDuplicatesSparkArgumentCollection,
    finder: &mut OpticalDuplicateFinder,
    reads: &[SAMRecord],
    partitions: &[usize],
    markOptical: bool,
) -> HtsResult<Vec<Partition>> {
    use MarkDuplicatesSparkRecord as R;
    let strategy = mdArgs.duplicatesScoringStrategy;
    let flow = mdArgs.flow.isFlowEnabled();
    let groupIndex = getHeaderReadGroupIndexMap(header)?;
    let libraries = constructLibraryIndex(header)?;
    let mut groups = Groups::default();
    let mut input = reads;
    let mut paired = Vec::with_capacity(2);
    for (index, &size) in partitions.iter().enumerate() {
        let partitionIndex = i32::try_from(index).map_err(|_| "Invalid Spark partition index")? as u32;
        let (chunk, rest) = input.split_at_checked(size).ok_or("Invalid partition size")?;
        input = rest;
        let mut mappedReads = chunk.iter().filter(|read| mapped(read)).peekable();
        while let Some(first) = mappedReads.peek() {
            let name = first.getReadName().ok_or("Null read name")?;
            let mut primary = 0usize;
            paired.clear();
            while mappedReads
                .peek()
                .is_some_and(|read| read.getReadName() == Some(name))
            {
                let read = mappedReads.next().ok_or("Missing grouped read")?;
                if read.getFlags() & (0x100 | 0x800) != 0 {
                    continue;
                }
                primary += 1;
                let end = ReadEnd::fromMapped(read, header, &libraries)?;
                if readHasMappedMate(read) {
                    groups.splitByType(R::EmptyFragment(EmptyFragment::new(end)));
                    paired.push((read, end));
                } else if flow {
                    let (key, fragment) = FlowModeFragment::new(
                        name, partitionIndex, read, header, end, mdArgs,
                    )?;
                    groups.splitByType(R::FlowModeFragment(key, fragment));
                } else {
                    groups.splitByType(R::Fragment(Fragment::new(name, partitionIndex, read, end, strategy)?));
                }
            }
            if primary > 2 {
                return Err(user(format!("MarkDuplicatesSpark only supports singleton fragments and pairs. We found the following group with >2 primary reads: ( {primary} number of reads).")));
            }
            if primary == 0 || paired.len() == 1 {
                groups.splitByType(R::getPassthrough(name, index));
            } else if paired.len() == 2 {
                let rg = paired[0]
                    .0
                    .getStringAttribute(SAMTag::RG)
                    .map_err(user)?
                    .ok_or("Missing read group")?;
                let index = *groupIndex.get(rg).ok_or("Missing read group index")?;
                groups.splitByType(R::Pair(Pair::new(
                    name, partitionIndex, paired[0], paired[1], strategy, index,
                )?));
            }
        }
    }
    if !input.is_empty() {
        return Err("Incomplete partition sizes".into());
    }
    markDuplicateRecords(mdArgs, groups, partitions.len(), finder, markOptical)
}
