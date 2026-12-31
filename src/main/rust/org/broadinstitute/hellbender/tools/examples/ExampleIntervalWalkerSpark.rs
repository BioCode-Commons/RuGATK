//! A whole interval is one Spark record even when it has no overlapping reads.
use super::{user, FeatureDataSource, HtsResult, ParsedArguments};
use crate::{
    failure::Failure,
    gatk_path::GATKPath,
    gatk_spark_tool::{bamPartitionSplitSize, GATKSparkTool},
    interval_walker_spark::IntervalWalkerSpark,
    read_walker_native::mapped,
    reads_spark_source::ReadsSparkSource,
    reference_context_native::ReferenceContext,
    simple_interval::SimpleInterval,
    spark_sharder::{Groups, SparkSharder},
};
use std::{
    collections::HashMap,
    fs,
    io::{BufWriter, Write},
};

fn error(e: std::io::Error) -> Failure {
    Failure(3, e.to_string())
}

fn write_record(
    out: &mut impl Write,
    interval: &SimpleInterval,
    spans: &[(i32, i32)],
    reference: Option<&mut ReferenceContext>,
    variants: &mut [FeatureDataSource],
) -> HtsResult<()> {
    let (name, start, end) = (interval.getContig(), interval.getStart(), interval.getEnd());
    writeln!(out, "Current interval: {interval}").map_err(error)?;
    if let Some(source) = reference {
        let bases = source.getBases(name, start, end)?;
        writeln!(
            out,
            "\tOverlapping reference bases: {}\n",
            String::from_utf8_lossy(&bases)
        )
        .map_err(error)?;
    }
    for &(a, b) in spans {
        writeln!(out, "\tOverlapping read at {name}:{a}-{b}").map_err(error)?;
    }
    writeln!(out).map_err(error)?;
    if !variants.is_empty() {
        for input in variants {
            for v in input.getValues(name, start, end, 0)? {
                let alt = v
                    .getAlternateAlleles()
                    .iter()
                    .map(ToString::to_string)
                    .collect::<Vec<_>>()
                    .join(", ");
                writeln!(
                    out,
                    "\tOverlapping variant at {}:{}-{}. Ref: {} Alt(s): [{alt}]",
                    v.getContig(),
                    v.getStart(),
                    v.getEnd(),
                    v.getReference()
                )
                .map_err(error)?;
            }
        }
        writeln!(out).map_err(error)?;
    }
    // TextOutputFormat appends a record separator after the mapped string.
    writeln!(out).map_err(error)
}

pub(super) fn run(
    ctx: GATKSparkTool,
    args: &ParsedArguments,
    variants: &mut [FeatureDataSource],
    permissions: crate::non_checksum_local_file_system::OutputPermissions,
) -> HtsResult<()> {
    let shuffle = args.get("shuffle") == Some("true");
    let intervals = ctx.intervals.as_deref().ok_or("Missing intervals")?;
    let walker = IntervalWalkerSpark { shuffle };
    let (bounds, max_len) = walker.getIntervals(intervals, |b, m, _| Ok((b, m)))?;
    let mut reads = ctx
        .reads
        .ok_or_else(|| Failure(3, "Missing reads for Spark interval traversal".into()))?;
    let header = reads.sharedHeader();
    let dict = header.getSequenceDictionary();
    let length = GATKPath::fromArguments(args, "input")?
        .ok_or("Missing input")?
        .toPath()?
        .metadata()
        .map_err(user)?
        .len();
    let (split, count) = ReadsSparkSource::bamPartitionLayout(
        length,
        bamPartitionSplitSize(args)?,
        args.get("use-nio") == Some("true"),
    );
    if !shuffle && count > 1 {
        reads.includeFileSource()?;
    }
    let mut groups = Groups::withPartitions(count);
    let width = intervals
        .iter()
        .map(SimpleInterval::size)
        .max()
        .unwrap_or(1);
    let sharder = SparkSharder::new(Some(intervals), dict, width);
    let mut index = HashMap::<&str, Vec<usize>>::new();
    let mut spans = vec![Vec::<(i32, i32)>::new(); bounds.len()];
    for (i, b) in bounds.iter().enumerate() {
        index.entry(b.getContig()).or_default().push(i);
    }
    let mut first = None;
    reads.forEachRead(ctx.filters, Some(intervals), ctx.unmapped, |read| {
        if !mapped(read) {
            if !shuffle {
                let owner = ReadsSparkSource::bamPartitionIndex(read, split, count)?;
                return Err(crate::pileup_spark::compareUnmapped(
                    !matches!(first,Some((prev,_,_)) if prev==owner),
                ));
            }
            return Ok(());
        }
        let name = read.getReferenceName();
        let (a, b) = (
            read.getAlignmentStart(),
            read.getAlignmentEnd().map_err(user)?,
        );
        if shuffle {
            sharder.groupByKey(&mut groups, read)?;
        } else {
            let owner = ReadsSparkSource::bamPartitionIndex(read, split, count)?;
            let seq = dict.getSequenceIndex(name);
            let (old, prior, start) = *first.get_or_insert((owner, seq, a));
            if owner != old {
                // SparkSharder uses Java int addition for the next split's
                // padded end, even when maxLocatableLength is Integer.MAX_VALUE.
                SimpleInterval::validatePositions(
                    Some(name),
                    if seq == prior { start } else { 1 },
                    a.wrapping_add(max_len),
                )
                .map_err(|e| crate::queryname_sam::exception(e.class, e.message))?;
            }
        }
        if let Some(ids) = index.get(name) {
            let from = ids.partition_point(|&i| bounds[i].getEnd() < a);
            for &i in &ids[from..] {
                if bounds[i].getStart() > b {
                    break;
                }
                spans[i].push((a, b));
            }
        }
        Ok(())
    })?;
    let mut parts = vec![Vec::new(); count];
    if shuffle {
        let ids: HashMap<_, _> = intervals.iter().enumerate().map(|(i, v)| (v, i)).collect();
        for key in groups.boundaries() {
            let p = i64::from(key.hashCode()).rem_euclid(count as i64) as usize;
            parts[p].push(ids[key.getInterval()]);
        }
    } else if let Some((owner, seq, start)) = first {
        for (i, b) in bounds.iter().enumerate() {
            let before = (dict.getSequenceIndex(b.getContig()), b.getEnd()) < (seq, start);
            parts[if before { 0 } else { owner }].push(i);
        }
    } else if !intervals.is_empty() {
        return Err(Failure(3,format!("java.lang.ArrayIndexOutOfBoundsException: Index -1 out of bounds for length {count}")));
    }
    let mut reference = GATKPath::fromArguments(args, "reference")?
        .map(|p| ReferenceContext::new(p.toPath()?))
        .transpose()?;
    let dir = crate::pileup_spark::createOutput(args, permissions)?;
    let file = |i| dir.join(format!("part-{i:05}"));
    let mut created = 0;
    let result = (|| -> HtsResult<()> {
        for (p, ids) in parts.into_iter().enumerate() {
            let mut out = BufWriter::new(permissions.createNew(file(p)).map_err(error)?);
            created += 1;
            for i in ids {
                write_record(
                    &mut out,
                    &intervals[i],
                    &spans[i],
                    reference.as_mut(),
                    variants,
                )?;
            }
            out.flush().map_err(error)?;
        }
        if let Some(r) = reference {
            r.close()?;
        }
        permissions.createNew(dir.join("_SUCCESS")).map_err(error)?;
        Ok(())
    })();
    if result.is_err() {
        for i in 0..created {
            let _ = fs::remove_file(file(i));
        }
        let _ = fs::remove_dir(dir);
    }
    result
}
