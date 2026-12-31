//! Local execution of ExtractSVEvidenceSpark with original BAM split boundaries.
#![allow(non_snake_case)]
use crate::{
    failure::{Failure, HtsResult},
    find_breakpoint_evidence_spark::{
        buildMetadata, evidenceLength, findGenomewideHighCoverageIntervalsToIgnore, EvidenceInput, ReadSummaries,
    },
    gatk_spark_tool::{bamPartitionSplitSize, GATKSparkTool},
    structural_variation_discovery_arguments::FindBreakpointEvidenceSparkArgumentCollection,
    sv_read_classifier::ReadClassifier,
    sv_read_filter::SVReadFilter,
    sv_read_metadata::ReadMetadata,
    sv_interval::SVInterval,
    sv_interval_tree::SVIntervalTree,
    variant_walker::native::user,
};
use ruhtsjdk::htsjdk::{
    io::{HtsPath, IOPath},
    samtools::{util::BlockCompressedInputStream, BAMRecordCodec, SAMRecord, ValidationStringency},
};
use rupicard_barclay::argparser::command_line_argument_parser::ParsedArguments;
use std::{
    fs::{self, File},
    io::{self, BufWriter, Write},
    path::Path,
};

fn failure(e: io::Error) -> Failure {
    Failure(3, e.to_string())
}
pub(crate) fn validatePartition(ctx: &GATKSparkTool, args: &ParsedArguments) -> HtsResult<()> {
    let input = HtsPath::new(args.get("input").ok_or("Missing reads")?).map_err(user)?;
    if ctx.intervals.is_some() && !ctx.reads.as_ref().ok_or("Missing reads")?.hasIndex() {
        let uri = input.getURI().replacen("file:///", "file:/", 1);
        return Err(Failure(3,format!("java.lang.IllegalArgumentException: Intervals set but no index file found for {uri}")));
    }
    let length = input
        .toPath()
        .map_err(user)?
        .metadata()
        .map_err(user)?
        .len();
    let split = bamPartitionSplitSize(args)?;
    let maximum = match (args.get("use-nio") == Some("true"), split) {
        (true, v) if v > 0 => v as u64,
        (true, _) => 128 << 20,
        (false, v) if v > 0 => (v as u64).min(32 << 20),
        _ => 32 << 20,
    };
    if length > maximum {
        return Err(Failure(
            69,
            "SV metadata requires one local input partition.".into(),
        ));
    }
    Ok(())
}

fn emit(
    writer: &mut BufWriter<File>,
    classifier: &mut ReadClassifier<'_>,
    item: Option<&(SAMRecord, i32, i32)>,
) -> HtsResult<()> {
    for evidence in classifier.apply(item)? {
        writeln!(writer, "{}", evidence.stringRep()).map_err(failure)?;
    }
    Ok(())
}

/// Plain pairs need only coordinates, length, library and orientation.
/// Seek to a BAM record when testing the pair identified an outlier, or
/// when its original CIGAR, tags, mate, name or qualities may be needed.
fn classifySummaries(
    args: &ParsedArguments,
    metadata: &ReadMetadata,
    filter: &SVReadFilter,
    ignore: &SVIntervalTree,
    summaries: ReadSummaries,
    directory: &Path,
    tmp: &Path,
) -> HtsResult<()> {
    let spec = HtsPath::new(args.get("input").ok_or("Missing reads")?).map_err(user)?;
    let mut input = BlockCompressedInputStream::fromFile(spec.toPath().map_err(user)?)
        .map_err(failure)?;
    let codec = BAMRecordCodec::new(metadata.header.clone());
    let groups = std::iter::once(None)
        .chain(metadata.header.getReadGroups().iter().map(|group| group.getLibrary()))
        .map(|name| metadata.libraries.iter().position(|(n, _)| n.as_deref() == name))
        .collect::<Vec<_>>();
    let (counts, mut rows) = summaries.intoReader();
    for (id, count) in counts.into_iter().enumerate() {
        let mut classifier = ReadClassifier::new(metadata, filter, ignore);
        let mut out = BufWriter::new(File::create_new(tmp).map_err(failure)?);
        for _ in 0..count {
            let (offset, [contig, start, end, aligned, tlen, group]) =
                ReadSummaries::read(&mut rows).map_err(failure)?;
            if group != 0 {
                let index = group.unsigned_abs() as usize - 1;
                if let Some(&Some(library)) = groups.get(index) {
                    let interval = SVInterval::new(contig, start, end)?;
                    if let Some(events) = classifier.applyPair(interval, tlen, library, group > 0)? {
                        for evidence in events {
                            writeln!(out, "{}", evidence.stringRep()).map_err(failure)?;
                        }
                        continue;
                    }
                }
            }
            let changed = || Failure(3, "BAM record changed during SV classification".into());
            input.seek(offset).map_err(failure)?;
            let mut bam = codec.decodeFrom(&mut input).map_err(user)?.ok_or_else(changed)?;
            bam.setValidationStringency(ValidationStringency::SILENT);
            let read = bam.intoSAMRecord().map_err(user)?;
            if metadata.header.getSequenceIndex(read.getReferenceName()) != contig
                || read.getAlignmentStart() != start
                || read.getAlignmentEnd().map_err(user)? != end
                || read.getInferredInsertSize() != tlen
            {
                return Err(changed());
            }
            emit(&mut out, &mut classifier, Some(&(read, contig, aligned)))?;
        }
        emit(&mut out, &mut classifier, None)?;
        out.flush().map_err(failure)?;
        drop(out);
        fs::rename(tmp, directory.join(format!("part-{id:05}"))).map_err(failure)?;
    }
    input.close().map_err(failure)
}

/// Repeat only the read traversal once the genome-wide statistics are
/// available. This corresponds to the downstream Spark mapPartitions
/// stage. No classified reads, evidence or open writers span partitions.
fn classifyPartitions(
    context: &crate::spark_context_factory::LocalSparkContext,
    args: &ParsedArguments,
    metadata: &ReadMetadata,
    filter: &SVReadFilter,
    ignore: &SVIntervalTree,
    counts: &[usize],
    directory: &Path,
    tmp: &Path,
) -> HtsResult<()> {
    let input = GATKSparkTool::initializeInputs(context, args, &["WellformedReadFilter"])?;
    let reads = input.reads.ok_or("Missing reads")?;
    let changed = || Failure(3, "BAM read count changed during SV classification".into());
    let open = || File::create_new(tmp).map(BufWriter::new).map_err(failure);
    let close = |id: usize, mut writer: BufWriter<File>, classifier: &mut ReadClassifier<'_>| {
        emit(&mut writer, classifier, None)?;
        writer.flush().map_err(failure)?;
        drop(writer);
        fs::rename(tmp, directory.join(format!("part-{id:05}"))).map_err(failure)
    };
    let mut id = 0;
    let mut seen = 0usize;
    let mut writer = Some(open()?);
    let mut classifier = ReadClassifier::new(metadata, filter, ignore);
    reads.forEachOwnedRead(vec![], input.intervals.as_deref(), input.unmapped, |read| {
        while counts.get(id) == Some(&seen) {
            close(id, writer.take().ok_or_else(changed)?, &mut classifier)?;
            id += 1;
            if id == counts.len() {
                return Err(changed());
            }
            classifier = ReadClassifier::new(metadata, filter, ignore);
            writer = Some(open()?);
            seen = 0;
        }
        seen += 1;
        let contig = metadata.header.getSequenceIndex(read.getReferenceName());
        if SVReadFilter::isMappedToPrimaryContig(&read, contig, &metadata.crossContigsToIgnore) {
            if let Some(aligned) = evidenceLength(&read, None, filter)? {
                emit(writer.as_mut().ok_or_else(changed)?, &mut classifier, Some(&(read, contig, aligned)))?;
            }
        }
        Ok(())
    })?;
    if counts.get(id) != Some(&seen) || counts[id + 1..].iter().any(|&n| n != 0) {
        return Err(changed());
    }
    close(id, writer.ok_or_else(changed)?, &mut classifier)?;
    for tail in id + 1..counts.len() {
        close(tail, open()?, &mut ReadClassifier::new(metadata, filter, ignore))?;
    }
    Ok(())
}

pub(crate) fn runTool(
    context: &crate::spark_context_factory::LocalSparkContext,
    ctx: GATKSparkTool,
    args: &ParsedArguments,
    params: FindBreakpointEvidenceSparkArgumentCollection,
) -> HtsResult<()> {
    let (layout, bamLength) = crate::calc_metadata_spark::partitionLayout(&ctx, args)?;
    // Use summaries for BAM inputs above the standard Hadoop split
    // size. Smaller files keep a limited number of complete candidates.
    let limit = bamLength.map(|bytes| {
        if bytes > 32 << 20 { 0 } else { 1 << 18 }
    });
    let filter = SVReadFilter(params);
    let EvidenceInput {
        metadata,
        coverage,
        reads,
        partition_sizes: counts,
        replay,
        summaries,
    } = buildMetadata(ctx, args, &filter, layout, limit)?;
    let ignore = findGenomewideHighCoverageIntervalsToIgnore(&metadata, coverage, &filter, args)?;
    let output = HtsPath::new(args.get("output").ok_or("Missing output")?).map_err(user)?;
    let directory = output.toPath().map_err(user)?;
    if let Some(parent) = directory.parent() {
        fs::create_dir_all(parent).map_err(failure)?
    }
    if let Err(e) = fs::create_dir(directory) {
        if e.kind() == io::ErrorKind::AlreadyExists {
            let path = std::path::absolute(directory).map_err(failure)?;
            return Err(Failure(3,format!("org.apache.hadoop.mapred.FileAlreadyExistsException: Output directory file:{} already exists",path.display())));
        }
        return Err(failure(e));
    }
    let tmp = directory.join("_temporary");
    let save = || -> HtsResult<()> {
        if let Some(index) = summaries {
            classifySummaries(args, &metadata, &filter, &ignore, index, directory, &tmp)?;
        }
        if replay {
            classifyPartitions(context, args, &metadata, &filter, &ignore, &counts, directory, &tmp)?;
        }
        for (id, partition) in reads.into_iter().enumerate() {
            // ReadClassifier maintains window state. A fresh instance and
            // its terminal sentinel are required for each mapPartitions call.
            let mut classifier = ReadClassifier::new(&metadata, &filter, &ignore);
            let mut out = BufWriter::new(File::create_new(&tmp).map_err(failure)?);
            let records = crate::flat_map_gluer::applyMapFunc(
                |item| classifier.apply(item),
                partition.iter().map(Some),
                Some(None),
            );
            for evidence in records {
                writeln!(out, "{}", evidence?.stringRep()).map_err(failure)?;
            }
            out.flush().map_err(failure)?;
            drop(out);
            fs::rename(&tmp, directory.join(format!("part-{id:05}"))).map_err(failure)?;
        }
        File::create_new(directory.join("_SUCCESS")).map_err(failure)?;
        Ok(())
    };
    let result = save();
    if result.is_err() {
        let _ = fs::remove_file(tmp);
    }
    result
}
