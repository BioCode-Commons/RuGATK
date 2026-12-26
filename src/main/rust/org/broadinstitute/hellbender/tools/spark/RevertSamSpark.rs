//! RevertSamSpark follows the original per-read transformations in order.
//! The default sets the output header to queryname without reordering reads.
#![allow(non_snake_case)]
use crate::{
    failure::{Failure, HtsResult},
    gatk_spark_tool::GATKSparkTool,
    read_utils_native::getOriginalBaseQualities,
    reads_spark_sink::{ReadsSparkSink, WriteArguments},
    variant_walker::native::user,
};
use ruhtsjdk::htsjdk::samtools::{SAMFileHeader, SAMRecord, SAMTag, SortOrder};
use ruhtsjdk::htsjdk::{
    io::{HtsPath, IOPath},
    samtools::util::{
        FastqQualityFormat, FileContext, QualityEncodingDetector, SamQualityRecord,
        SolexaQualityConverter,
    },
};
use rupicard_barclay::argparser::command_line_argument_parser::{
    ArgumentSpec as Spec, ParsedArguments,
};
use std::{collections::HashMap, path::Path, sync::Arc};

pub(crate) const ARGUMENTS: [Spec<'static>; 12] = [
    Spec::new("output-map", "", false, false),
    Spec::new("output-by-readgroup", "", true, false),
    Spec::new("output-by-readgroup-file-format", "", false, false),
    Spec::new("sanitize", "", true, false),
    Spec::new("keep-first-duplicate", "", true, false),
    Spec::new("dont-restore-original-qualities", "", true, false),
    Spec::new("remove-duplicate-information", "", true, false),
    Spec::new("keep-alignment-information", "", true, false),
    Spec::new("attributes-to-clear", "", false, true),
    Spec::new("remove-default-attributes-to-clear", "", true, false),
    Spec::new("sample-alias", "ALIAS", false, false),
    Spec::new("library-name", "", false, false),
];

pub(crate) fn getDefaultReadFilters() -> &'static [&'static str] {
    &["AllowAllReadsReadFilter"]
}

fn enabled(args: &ParsedArguments, key: &str) -> bool {
    args.get(key) == Some("true")
}

fn order(args: &ParsedArguments) -> HtsResult<SortOrder> {
    let raw = args.get("sort-order").unwrap_or("queryname");
    SortOrder::valueOf(raw).map_err(|_|Failure(1,format!("Argument sort-order has a bad value: {raw}. '{raw}' is not a valid value for SortOrder. Allowed values are Possible values: {{unsorted, queryname, coordinate, duplicate, unknown}} ")))
}

pub(crate) fn customCommandLineValidation(args: &ParsedArguments) -> HtsResult<()> {
    if let Some(raw) = args.get("output-by-readgroup-file-format") {
        if !matches!(raw, "dynamic" | "bam" | "sam" | "cram") {
            return Err(Failure(1,format!("Argument output-by-readgroup-file-format has a bad value: {raw}. '{raw}' is not a valid value for FileType. Allowed values are sam (Generate SAM files.)\nbam (Generate BAM files.)\ncram (Generate CRAM files.)\ndynamic (Generate files based on the extension of input.)")));
        }
    }
    if !args.has("output") && !args.has("output-map") {
        return Err(Failure(1,"Argument output was missing: Argument 'output' is required unless one of {[output-map]} are provided".into()));
    }
    if args.has("output") && args.has("output-map") {
        return Err(Failure(
            1,
            "Argument 'output' cannot be used in conjunction with argument(s) output-map".into(),
        ));
    }
    if !enabled(args, "sanitize") && enabled(args, "keep-first-duplicate") {
        return Err(Failure(
            1,
            "Command Line Validation failed:'keepFirstDuplicate' cannot be used without 'sanitize'"
                .into(),
        ));
    }
    if args.has("output-map") {
        return Err(Failure(
            69,
            "RevertSamSpark output maps are unavailable.".into(),
        ));
    }
    Ok(())
}

fn validateHeaderOverrides(
    header: &SAMFileHeader,
    sample: Option<&str>,
    library: Option<&str>,
) -> HtsResult<()> {
    if sample.is_none() && library.is_none() {
        return Ok(());
    }
    let Some((first, others)) = header.getReadGroups().split_first() else {
        return Ok(());
    };
    let null = |name: &str| {
        Failure(3,format!("java.lang.NullPointerException: Cannot invoke \"String.equals(Object)\" because the return value of \"htsjdk.samtools.SAMReadGroupRecord.get{name}()\" is null"))
    };
    let mut sameSample = true;
    let mut sameLibrary = true;
    for rg in others {
        sameSample &= Some(first.getSample().ok_or_else(|| null("Sample"))?) == rg.getSample();
        sameLibrary &= Some(first.getLibrary().ok_or_else(|| null("Library"))?) == rg.getLibrary();
    }
    if sample.is_some() && !sameSample {
        return Err(user("Read groups have multiple values for sample.  A value for sampleAlias cannot be supplied."));
    }
    if library.is_some() && !sameLibrary {
        return Err(user("Read groups have multiple values for library name.  A value for library name cannot be supplied."));
    }
    Ok(())
}

fn createOutHeader(
    input: &SAMFileHeader,
    sortOrder: SortOrder,
    removeAlignmentInformation: bool,
) -> SAMFileHeader {
    let mut out = SAMFileHeader::new();
    out.setSortOrder(sortOrder);
    if !removeAlignmentInformation {
        out.setSequenceDictionary(input.getSequenceDictionary().clone());
        out.setProgramRecords(input.getProgramRecords().iter().cloned());
    }
    out
}

fn getReadGroupHeaderMap(
    input: &SAMFileHeader,
    args: &ParsedArguments,
) -> HtsResult<SAMFileHeader> {
    let sample = args.get("sample-alias");
    let library = args.get("library-name");
    validateHeaderOverrides(input, sample, library)?;
    let mut header = createOutHeader(
        input,
        order(args)?,
        !enabled(args, "keep-alignment-information"),
    );
    for mut group in input.getReadGroups().iter().cloned() {
        if sample.is_some() {
            group.setSample(sample);
        }
        if library.is_some() {
            group.setLibrary(library);
        }
        header.addReadGroup(group).map_err(user)?;
    }
    Ok(header)
}

fn revertReads(
    args: &ParsedArguments,
) -> HtsResult<impl FnMut(&mut SAMRecord) -> HtsResult<()> + Send + 'static> {
    let keepAlignmentInformation = enabled(args, "keep-alignment-information");
    let keepDuplicateInformation = enabled(args, "remove-duplicate-information");
    let dontRestoreOriginalQualities = enabled(args, "dont-restore-original-qualities");
    // In 4.7.0.0, addAll on the unmodifiable DEFAULT_ATTRIBUTES_TO_CLEAR
    // throws even if no extra tags were requested.
    if enabled(args, "remove-default-attributes-to-clear") {
        return Err(Failure(3, "java.lang.UnsupportedOperationException".into()));
    }
    let attributesToClear = args.values("attributes-to-clear").to_vec();
    Ok(move |read: &mut SAMRecord| {
        if !dontRestoreOriginalQualities {
            if let Some(qualities) = getOriginalBaseQualities(read)? {
                read.setBaseQualities(qualities);
                read.setAttribute(SAMTag::OQ, None).map_err(user)?;
            }
        }
        if !keepDuplicateInformation {
            read.setDuplicateReadFlag(false);
        }
        if !keepAlignmentInformation {
            if read.getReadNegativeStrandFlag() {
                read.reverseComplementInPlace(true).map_err(user)?;
                read.setReadNegativeStrandFlag(false);
            }
            read.setReadUnmappedFlag(true);
            read.setReferenceIndex(SAMRecord::NO_ALIGNMENT_REFERENCE_INDEX)
                .map_err(user)?;
            read.setAlignmentStart(SAMRecord::NO_ALIGNMENT_START);
            read.setMappingQuality(SAMRecord::NO_MAPPING_QUALITY);
            read.setCigarString(SAMRecord::NO_ALIGNMENT_CIGAR);
            read.setInferredInsertSize(0);
            read.setSecondaryAlignment(false);
            read.setProperPairFlag(false);
            // SAMRecordToGATKReadAdapter.setMateIsUnplaced sets PAIRED first.
            read.setReadPairedFlag(true);
            read.setMateUnmappedFlag(true);
            read.setMateNegativeStrandFlag(false);
            read.setMateReferenceIndex(SAMRecord::NO_ALIGNMENT_REFERENCE_INDEX)
                .map_err(user)?;
            read.setMateAlignmentStart(SAMRecord::NO_ALIGNMENT_START);
            for tag in &attributesToClear {
                read.setAttribute(tag.as_str(), None).map_err(user)?;
            }
        }
        Ok(())
    })
}

fn getDefaultExtension(input: &HtsPath, args: &ParsedArguments) -> HtsResult<&'static str> {
    match args
        .get("output-by-readgroup-file-format")
        .unwrap_or("dynamic")
    {
        "sam" => Ok(".sam"),
        "bam" => Ok(".bam"),
        "cram" => Ok(".cram"),
        "dynamic" => Ok(if input.isCram() {
            ".cram"
        } else if input.isSam() {
            ".sam"
        } else {
            ".bam"
        }),
        _ => Err(Failure(69, "Unsupported read-group output format.".into())),
    }
}

struct Qualities(String);
impl SamQualityRecord for Qualities {
    fn getBaseQualityString(&self) -> &str {
        &self.0
    }
}

fn readGroup(read: &SAMRecord) -> HtsResult<&str> {
    read.getStringAttribute(SAMTag::RG)
        .map_err(user)?
        .ok_or_else(|| Failure(69, "Missing read group in RevertSamSpark.".into()))
}

fn createReadGroupFormatMap(
    records: &[SAMRecord],
    header: &SAMFileHeader,
) -> HtsResult<HashMap<String, FastqQualityFormat>> {
    let mut observations = HashMap::new();
    for rg in header.getReadGroups() {
        let id = rg.getReadGroupId().ok_or("Missing read-group ID")?;
        observations.insert(id, (QualityEncodingDetector::new(), 0i64));
    }
    for read in records {
        let Some((detector, seen)) = observations.get_mut(readGroup(read)?) else {
            continue;
        };
        if *seen >= QualityEncodingDetector::DEFAULT_MAX_RECORDS_TO_ITERATE {
            continue;
        }
        // If original qualities were restored, OQ was already consumed by
        // revertReads. Otherwise the detector deliberately ignores OQ.
        let quality = Qualities(
            read.getBaseQualityString()
                .map_err(user)?
                .unwrap_or_default(),
        );
        detector.addSamRecord(&quality).map_err(user)?;
        *seen += 1;
    }
    observations
        .into_iter()
        .filter(|(_, (_, n))| *n > 0)
        .map(|(id, (detector, _))| {
            let format = detector
                .generateBestGuess(FileContext::SAM, None)
                .map_err(user)?;
            Ok((id.to_owned(), format))
        })
        .collect()
}

pub(crate) fn putReadsWithTheSameNameInTheSamePartition(
    records: &[SAMRecord],
    sizes: Vec<usize>,
) -> HtsResult<Vec<usize>> {
    // SparkUtils moves the entire first name group to the preceding
    // partition even if that name does not straddle the original split.
    let mut result = sizes.clone();
    let mut start = sizes[0];
    for i in 1..sizes.len() {
        let part = &records[start..start + sizes[i]];
        if let Some(first) = part.first() {
            let n = part
                .iter()
                .take_while(|r| r.getReadName() == first.getReadName())
                .count();
            if i > 1
                && result[i - 1] == 0
                && start > 0
                && records[start - 1].getReadName() == first.getReadName()
            {
                return Err(Failure(
                    69,
                    "A read-name group spans more than two Spark partitions.".into(),
                ));
            }
            result[i - 1] += n;
            result[i] -= n;
        }
        start += sizes[i];
    }
    Ok(result)
}

fn sanitize(
    mut records: Vec<SAMRecord>,
    input: &SAMFileHeader,
    grouped: bool,
    keepFirst: bool,
    reducers: usize,
    rddId: u32,
) -> HtsResult<(Vec<SAMRecord>, Vec<usize>)> {
    let formats = createReadGroupFormatMap(&records, input)?;
    records
        .retain(|r| r.getReadLength() as usize == r.getBaseQualities().unwrap_or_default().len());
    let sizes = if !grouped {
        let key = crate::read_query_name_comparator::ReadQueryNameComparator;
        let sizes =
            crate::spark_utils::sortUsingElementsAsKeys(&mut records, reducers, rddId, |a, b| {
                key.compare(a, b).map(|n| n.cmp(&0))
            })?;
        putReadsWithTheSameNameInTheSamePartition(&records, sizes)?
    } else {
        vec![records.len()]
    };
    let mut emitted = vec![0usize; sizes.len()];
    let mut partition = 0;
    let mut remaining = sizes[0];
    let mut records = records.into_iter().peekable();
    let mut result = Vec::new();
    let mut group = Vec::new();
    while let Some(read) = records.next() {
        group.push(read);
        while records
            .peek()
            .is_some_and(|r| r.getReadName() == group[0].getReadName())
        {
            group.push(records.next().unwrap());
        }
        while remaining == 0 {
            partition += 1;
            remaining = sizes[partition];
        }
        remaining = remaining
            .checked_sub(group.len())
            .ok_or("A read name crosses a corrected Spark boundary")?;
        let (mut firsts, mut seconds, mut unpaired) = (0, 0, 0);
        let (mut first, mut second, mut single) = (0, 0, 0);
        for (i, r) in group.iter().enumerate() {
            if !r.getReadPairedFlag() {
                if unpaired == 0 {
                    single = i;
                }
                unpaired += 1;
            } else {
                if r.getFirstOfPairFlag().map_err(user)? {
                    if firsts == 0 {
                        first = i;
                    }
                    firsts += 1;
                }
                if r.getSecondOfPairFlag().map_err(user)? {
                    if seconds == 0 {
                        second = i;
                    }
                    seconds += 1;
                }
            }
        }
        if firsts > 0 || seconds > 0 {
            if firsts != 1 || seconds != 1 {
                if !keepFirst || firsts == 0 || seconds == 0 {
                    group.clear();
                    continue;
                }
                if first == second {
                    return Err(Failure(
                        69,
                        "Both pair flags are set on a repeated read.".into(),
                    ));
                }
                group.swap(0, first);
                group.swap(1, if second == 0 { first } else { second });
                group.truncate(2);
            }
        } else if unpaired > 1 {
            if !keepFirst {
                group.clear();
                continue;
            }
            group.swap(0, single);
            group.truncate(1);
        }
        emitted[partition] += group.len();
        for mut r in group.drain(..) {
            if formats
                .get(readGroup(&r)?)
                .is_some_and(|f| *f != FastqQualityFormat::Standard)
            {
                let mut qualities = r
                    .tryGetBaseQualities()
                    .map_err(user)?
                    .unwrap_or_default()
                    .to_vec();
                for q in &mut qualities {
                    *q = q.wrapping_sub(SolexaQualityConverter::ILLUMINA_TO_PHRED_SUBTRAHEND as u8);
                }
                r.setBaseQualities(qualities);
            }
            result.push(r);
        }
    }
    Ok((result, emitted))
}

pub(crate) fn runTool(
    mut ctx: GATKSparkTool,
    args: &ParsedArguments,
    settings: WriteArguments,
) -> HtsResult<()> {
    let source = ctx.reads.as_mut().ok_or("Missing reads")?;
    let header = getReadGroupHeaderMap(source.getHeader(), args)?;
    source.transform = Some(Box::new(revertReads(args)?));
    let byGroup = enabled(args, "output-by-readgroup");
    let clean = enabled(args, "sanitize");
    if !byGroup && !clean {
        return ReadsSparkSink::writeReads(ctx, args, Arc::new(header), false, settings);
    }
    let input = HtsPath::new(args.get("input").ok_or("Missing input")?).map_err(user)?;
    let length = input
        .toPath()
        .map_err(user)?
        .metadata()
        .map_err(user)?
        .len();
    if length > 32 << 20 || crate::gatk_spark_tool::bamPartitionSplitSize(args)? > 0 {
        return Err(Failure(
            69,
            "Grouped RevertSamSpark output requires a single local input partition.".into(),
        ));
    }
    let output = args.get("output").ok_or("Missing output")?;
    let source = ctx.reads.take().ok_or("Missing reads")?;
    let grouped = source.readNameGrouped;
    let mut records = Vec::new();
    source.forEachOwnedRead(
        ctx.filters,
        ctx.intervals.as_deref(),
        ctx.unmapped,
        |read| {
            records.push(read);
            Ok(())
        },
    )?;
    let sizes = if clean {
        let reducers = settings.getRecommendedNumReducers(length);
        if reducers > 1 && !grouped && !input.isBam() {
            return Err(Failure(69, "Range partitioning requires BAM.".into()));
        }
        // RDD creation through GATKSparkTool.getReads, the selected maps
        // in revertReads, one quality detector filter per group, followed
        // by the length filter, mapToPair, and the sortByKey sample map.
        let mut index = input.toPath().map_err(user)?.as_os_str().to_owned();
        index.push(".sbi");
        let rddId = 15 - 2 * u32::from(Path::new(&index).is_file())
            + u32::from(!enabled(args, "dont-restore-original-qualities"))
            + u32::from(!enabled(args, "remove-duplicate-information"))
            + u32::from(!enabled(args, "keep-alignment-information"))
            + header.getReadGroups().len() as u32;
        let (cleaned, sizes) = sanitize(
            records,
            &header,
            grouped,
            enabled(args, "keep-first-duplicate"),
            reducers,
            rddId,
        )?;
        records = cleaned;
        sizes
    } else {
        vec![records.len()]
    };
    if !byGroup {
        return ReadsSparkSink::writePreparedReads(
            records,
            sizes,
            args,
            Arc::new(header),
            settings,
            output,
        );
    }
    if header.getReadGroups().is_empty() {
        return Err(user("The header is missing its read group map"));
    }
    let extension = getDefaultExtension(&input, args)?;
    let mut groups: HashMap<&str, (Vec<SAMRecord>, Vec<usize>)> = HashMap::new();
    for rg in header.getReadGroups() {
        let id = rg.getReadGroupId().ok_or("Missing read-group ID")?;
        if id.contains('/') {
            return Err(Failure(
                69,
                "Only a file name may be used as a read-group ID.".into(),
            ));
        }
        groups.insert(id, (Vec::new(), vec![0; sizes.len()]));
    }
    let mut records = records.into_iter();
    for (part, &count) in sizes.iter().enumerate() {
        for read in records.by_ref().take(count) {
            if let Some((bucket, counts)) = groups.get_mut(readGroup(&read)?) {
                counts[part] += 1;
                bucket.push(read);
            }
        }
    }
    for rg in header.getReadGroups() {
        let id = rg.getReadGroupId().ok_or("Missing read-group ID")?;
        let path = Path::new(output).join(format!("{id}{extension}"));
        let mut part = createOutHeader(
            &header,
            header.getSortOrder(),
            !enabled(args, "keep-alignment-information"),
        );
        part.addReadGroup(rg.clone()).map_err(user)?;
        let (records, sizes) = groups.remove(id).ok_or("Missing output read group")?;
        ReadsSparkSink::writePreparedReads(
            records,
            sizes,
            args,
            Arc::new(part),
            settings,
            path.to_str().ok_or("Invalid read-group path")?,
        )?;
    }
    Ok(())
}
