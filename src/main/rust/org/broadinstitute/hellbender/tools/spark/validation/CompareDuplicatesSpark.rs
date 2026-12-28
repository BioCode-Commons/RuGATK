//! Local two-input fragment comparison, including optional mismatch files.
#![allow(non_snake_case, non_camel_case_types)]
use crate::{
    failure::{Failure, HtsResult},
    gatk_spark_tool::{bamPartitionSplitSize, GATKSparkTool},
    mark_duplicates_spark_utils::{constructLibraryIndex, getLibraryForRead, UNKNOWN_LIBRARY},
    read_coordinate_comparator_native::ReadCoordinateComparator,
    read_walker_native::mapped,
    reads_key::{getKeyForFragment, KeyForFragment},
    reads_spark_sink::{ReadsSparkSink, WriteArguments},
    reads_spark_source::ReadsSparkSource,
    variant_walker::native::user,
};
use ruhtsjdk::htsjdk::{
    io::{HtsPath, IOPath},
    samtools::{SAMFileHeader, SAMRecord, SAMTag, SAMTagValue},
};
use rupicard_barclay::argparser::command_line_argument_parser::{
    ArgumentSpec as Spec, ParsedArguments,
};
use std::{
    collections::{HashMap, HashSet},
    sync::Arc,
};

pub(crate) const ARGUMENTS: [Spec<'static>; 4] = [
    Spec::new("input2", "I2", false, false).required(),
    Spec::new("print-summary", "", true, false),
    Spec::new("throw-on-diff", "", true, false),
    Spec::new("output2", "O2", false, false),
];

pub(crate) fn getDefaultReadFilters() -> &'static [&'static str] {
    &["AllowAllReadsReadFilter"]
}

#[derive(Copy, Clone, Debug, PartialEq, Eq)]
enum MatchType {
    EQUAL,
    SIZE_UNEQUAL,
    READ_MISMATCH,
    DIFF_NUM_DUPES,
    DIFFERENT_REPRESENTATIVE_READ,
}
use MatchType::*;
const VALUES: [MatchType; 5] = [
    EQUAL,
    SIZE_UNEQUAL,
    READ_MISMATCH,
    DIFF_NUM_DUPES,
    DIFFERENT_REPRESENTATIVE_READ,
];

fn removeNonReadGroupAttributes(mut read: SAMRecord) -> HtsResult<SAMRecord> {
    let group = read
        .getStringAttribute(SAMTag::RG)
        .map_err(user)?
        .map(str::to_owned);
    read.clearAttributes();
    if let Some(group) = group {
        read.setAttribute(SAMTag::RG, SAMTagValue::String(group))
            .map_err(user)?;
    }
    Ok(read)
}

// Keep the original start independently. ReadsKey packs only the low
// 16 bits of the reference index and can sign-extend a negative value.
fn splitByStart(
    read: &SAMRecord,
    header: &SAMFileHeader,
    libraryIndex: &HashMap<&str, i8>,
) -> HtsResult<(KeyForFragment, i32)> {
    let reverse = read.getReadNegativeStrandFlag();
    let (start, index) = if mapped(read) {
        let start = if reverse {
            read.getUnclippedEnd()
        } else {
            read.getUnclippedStart()
        }
        .map_err(user)?;
        (start, header.getSequenceIndex(read.getReferenceName()))
    } else {
        (0, -1)
    };
    let library = getLibraryForRead(read, header, UNKNOWN_LIBRARY)?;
    let id = libraryIndex.get(library).ok_or("Missing library index")?;
    Ok((getKeyForFragment(start, reverse, index, *id), start))
}

// Compare distinct duplicate records, including bases, qualities and RG.
// A matching hash is insufficient for SAMRecord.equals.
#[derive(Default)]
struct Dupes<'a> {
    buckets: HashMap<i32, Vec<&'a SAMRecord>>,
    size: usize,
}
impl<'a> Dupes<'a> {
    fn add(&mut self, record: &'a SAMRecord) -> HtsResult<()> {
        if record.getDuplicateReadFlag() {
            let bucket = self
                .buckets
                .entry(record.hashCode().map_err(user)?)
                .or_default();
            for other in &*bucket {
                if record.equals(other).map_err(user)? {
                    return Ok(());
                }
            }
            bucket.push(record);
            self.size += 1;
        }
        Ok(())
    }
    fn equals(&self, other: &Self) -> HtsResult<bool> {
        for (key, left) in &self.buckets {
            let Some(right) = other.buckets.get(key) else {
                return Ok(false);
            };
            if left.len() != right.len() {
                return Ok(false);
            }
            'records: for record in left {
                for candidate in right {
                    if record.equals(candidate).map_err(user)? {
                        continue 'records;
                    }
                }
                return Ok(false);
            }
        }
        Ok(true)
    }
}

fn getDupes(
    first: &mut [&SAMRecord],
    second: &mut [&SAMRecord],
    header: &SAMFileHeader,
) -> HtsResult<MatchType> {
    if first.len() != second.len() {
        return Ok(SIZE_UNEQUAL);
    }
    let comparator = ReadCoordinateComparator { header };
    first.sort_by(|a, b| comparator.compare(a, b));
    second.sort_by(|a, b| comparator.compare(a, b));
    let mut left = Dupes::default();
    let mut right = Dupes::default();
    for (&a, &b) in first.iter().zip(second.iter()) {
        if a.getReadName() != b.getReadName() {
            return Ok(READ_MISMATCH);
        }
        left.add(a)?;
        right.add(b)?;
    }
    if left.size != right.size {
        return Ok(DIFF_NUM_DUPES);
    }
    if !left.equals(&right)? {
        return Ok(DIFFERENT_REPRESENTATIVE_READ);
    }
    Ok(EQUAL)
}

fn compare(
    first: &[SAMRecord],
    second: &[SAMRecord],
    header: &SAMFileHeader,
    recordNames: bool,
) -> HtsResult<([Option<i32>; 5], HashSet<String>)> {
    let libraries = constructLibraryIndex(header)?;
    let mut groups = HashMap::<_, [Vec<&SAMRecord>; 2]>::new();
    for (side, input) in [first, second].into_iter().enumerate() {
        for read in input {
            let key = splitByStart(read, header, &libraries)?;
            groups.entry(key).or_default()[side].push(read);
        }
    }
    // Java checks key membership independently from its wrapping int total.
    let mut counts = [None; 5];
    let mut names = HashSet::new();
    for [mut left, mut right] in groups.into_values() {
        // The upstream flatMap traverses firstReadsMap.keySet() only.
        if left.is_empty() {
            continue;
        }
        if right.is_empty() {
            // Lists.newArrayList receives null for a missing start key.
            return Err(Failure(3, "java.lang.NullPointerException: null".into()));
        }
        let kind = getDupes(&mut left, &mut right, header)?;
        let total = counts[kind as usize].get_or_insert(0i32);
        *total = total.wrapping_add(1);
        if recordNames && kind != EQUAL {
            for record in left.into_iter().chain(right) {
                names.insert(record.getReadName().ok_or("Null read name")?.to_owned());
            }
        }
    }
    Ok((counts, names))
}

struct OutputPlan {
    reducers: usize,
    firstRdd: u32,
}

fn outputPlan(
    args: &ParsedArguments,
    settings: WriteArguments,
    input2: &HtsPath,
    grouped: [bool; 2],
) -> HtsResult<OutputPlan> {
    let input = HtsPath::new(args.get("input").ok_or("Missing reads")?).map_err(user)?;
    let length = input
        .toPath()
        .map_err(user)?
        .metadata()
        .map_err(user)?
        .len();
    let reducers = settings.getRecommendedNumReducers(length);
    if reducers <= 1 {
        return Ok(OutputPlan {
            reducers,
            firstRdd: 0,
        });
    }
    if !input.isBam() || !input2.isBam() {
        return Err(Failure(
            69,
            "Range partitioning requires local BAM inputs.".into(),
        ));
    }
    let split = bamPartitionSplitSize(args)?;
    let limit = match (args.get("use-nio") == Some("true"), split) {
        (true, n) if n > 0 => n as u64,
        (true, _) => 128 << 20,
        (false, n) if n > 0 => (n as u64).min(32 << 20),
        _ => 32 << 20,
    };
    if length.max(
        input2
            .toPath()
            .map_err(user)?
            .metadata()
            .map_err(user)?
            .len(),
    ) > limit
    {
        return Err(Failure(
            69,
            "Local Spark read output requires one input partition.".into(),
        ));
    }
    let hasSbi = |path: &HtsPath| -> HtsResult<u32> {
        let mut index = path.toPath().map_err(user)?.as_os_str().to_owned();
        index.push(".sbi");
        Ok(u32::from(std::path::Path::new(&index).is_file()))
    };
    // Standalone 4.7.0.0 allocates the first sortByKey key RDD after
    // loading both inputs and collecting names. Input 1 also supplies
    // the merged header, hence two fewer RDDs with an SBI, versus one
    // for input 2. Grouping by queryname adds four per input.
    let firstRdd = 35 - 2 * hasSbi(&input)? - hasSbi(input2)?
        + 4 * grouped.into_iter().map(u32::from).sum::<u32>();
    Ok(OutputPlan { reducers, firstRdd })
}

fn writeReads(
    mut records: Vec<SAMRecord>,
    names: &HashSet<String>,
    header: Arc<SAMFileHeader>,
    args: &ParsedArguments,
    settings: WriteArguments,
    output: &str,
    plan: &OutputPlan,
    second: bool,
) -> HtsResult<()> {
    records.retain(|read| read.getReadName().is_some_and(|n| names.contains(n)));
    // The first Spark sort and save allocate ten RDDs.
    let rddId = plan.firstRdd + 10 * u32::from(second);
    let sizes =
        ReadsSparkSink::sortSamRecordsToMatchHeader(&mut records, &header, plan.reducers, rddId)?;
    ReadsSparkSink::writePreparedReads(records, sizes, args, header, settings, output)
}

pub(crate) fn runTool(
    ctx: GATKSparkTool,
    args: &ParsedArguments,
    settings: WriteArguments,
) -> HtsResult<()> {
    let outputs=match (args.get("output"),args.get("output2")){
        (None,None)=>None,
        (Some(a),Some(b))=>Some((a,b)),
        _=>return Err(Failure(3,"java.lang.IllegalArgumentException: Arguments '--output' and '--output2' must both be specified together in order to write mismatch bams or not at all".into())),
    };
    let reads = ctx.reads.ok_or("Missing reads")?;
    let header = reads.sharedHeader();
    // Both RDDs are constructed before the first count. URI errors surface
    // immediately, while index failures belong to the corresponding action.
    let traversal = match reads.checkIntervalIndex(args, ctx.intervals.as_deref()) {
        Err(failure) if failure.0 == 2 => return Err(failure),
        result => result,
    };
    let input2 = args.get("input2").ok_or("Missing second reads input")?;
    let spec = HtsPath::new(input2).map_err(user)?;
    let reads2 = ReadsSparkSource::openParallelReads(
        &spec, args, ctx.workers, bamPartitionSplitSize(args)?,
    )?;
    traversal?;
    let grouped = [reads.readNameGrouped, reads2.readNameGrouped];
    let mut first = Vec::new();
    let mut second = Vec::new();
    reads.forEachOwnedRead(
        ctx.filters,
        ctx.intervals.as_deref(),
        ctx.unmapped,
        |read| {
            first.push(removeNonReadGroupAttributes(read)?);
            Ok(())
        },
    )?;
    if ctx.intervals.is_some() && !reads2.hasIndex() {
        return Err(ReadsSparkSource::missingIndexError(
            &spec, args.get("use-nio") == Some("true"),
        ));
    }
    reads2.forEachOwnedRead(Vec::new(), ctx.intervals.as_deref(), ctx.unmapped, |read| {
        second.push(removeNonReadGroupAttributes(read)?);
        Ok(())
    })?;
    if first.len() != second.len() {
        return Err(user(format!(
            "input bams have different numbers of mapped reads: {},{}",
            first.len(),
            second.len()
        )));
    }
    println!("processing bams with {} mapped reads", first.len());
    let firstDupesCount = first.iter().filter(|r| r.getDuplicateReadFlag()).count();
    let secondDupesCount = second.iter().filter(|r| r.getDuplicateReadFlag()).count();
    if firstDupesCount != secondDupesCount {
        println!(
            "BAMs have different number of total duplicates: {firstDupesCount},{secondDupesCount}"
        );
    }
    println!("first and second: {firstDupesCount},{secondDupesCount}");
    let (counts, names) = compare(&first, &second, &header, outputs.is_some())?;
    if let Some((a, b)) = outputs {
        let plan = outputPlan(args, settings, &spec, grouped)?;
        let mut header = match Arc::try_unwrap(header) {
            Ok(value) => value,
            Err(shared) => shared.tryClone().map_err(user)?,
        };
        header
            .setAttribute("in", Some("original read file source"))
            .map_err(user)?;
        let header = Arc::new(header);
        writeReads(
            first,
            &names,
            header.clone(),
            args,
            settings,
            a,
            &plan,
            false,
        )?;
        writeReads(second, &names, header, args, settings, b, &plan, true)?;
    }
    if counts[SIZE_UNEQUAL as usize].is_some() {
        return Err(user("The number of reads by the MarkDuplicates key were unequal, indicating that the BAMs are not the same"));
    }
    if counts[READ_MISMATCH as usize].is_some() {
        return Err(user("The reads grouped by the MarkDuplicates key were not the same, indicating that the BAMs are not the same"));
    }
    if args.get("print-summary") != Some("false") {
        // The original traverses a HashSet of enum identities. The order
        // varies between JVM invocations. Use declaration order locally.
        println!("##############################");
        for kind in VALUES {
            println!("{kind:?}: {}", counts[kind as usize].unwrap_or(0));
        }
    }
    if args.get("throw-on-diff") == Some("true") {
        for kind in VALUES.into_iter().skip(1) {
            if let Some(count) = counts[kind as usize] {
                return Err(user(format!(
                    "found difference between the two BAMs: {kind:?} with count {count}"
                )));
            }
        }
    }
    Ok(())
}
