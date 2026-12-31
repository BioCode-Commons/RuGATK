//! Reference windows include neighboring bases even outside -L boundaries.
use super::{close_tracks, tracks, user, HtsResult, ParsedArguments};
use crate::{
    gatk_path::GATKPath,
    read_walker_native::{read_filter::ReadFilter, sam::makeReadFilter, ReadsPathDataSource},
    reference_context_native::ReferenceContext,
    required_interval_argument_collection::resolveIntervals,
};
use ruhtsjdk::htsjdk::samtools::QueryInterval;
use std::{
    collections::BTreeMap,
    io::{self, Write},
};

// Mark every center whose one-base flanks intersect a record. A prefix sum
// per chunk gives presence at each center, counting overlapping records once.
fn mark(delta: &mut [[i64; 2]], column: usize, first: i32, last: i32, start: i32, end: i32) {
    let a = start.saturating_sub(1).max(first);
    let b = end.saturating_add(1).min(last);
    if a <= b {
        delta[(a - first) as usize][column] += 1;
        delta[(b - first) as usize + 1][column] -= 1;
    }
}

pub(super) fn run(args: &ParsedArguments) -> HtsResult<()> {
    let fasta = GATKPath::fromArguments(args, "reference")?.ok_or("Missing reference")?;
    let path = fasta.toPath()?;
    let mut reference = ReferenceContext::new(path)?;
    let mut reads = (!args.values("input").is_empty())
        .then(|| ReadsPathDataSource::new(args, Some(path)))
        .transpose()?;
    let header = reads.as_ref().map(ReadsPathDataSource::getSharedHeader);
    let read_dict = header.as_ref().map(|h| h.getSequenceDictionary());
    let dictionary = reference.getSequenceDictionary()?;
    let mut variants = tracks(
        args,
        Some(dictionary),
        read_dict,
        reads.as_ref().is_some_and(|s| s.has_cram),
    )?;
    let intervals = args
        .values("intervals")
        .iter()
        .map(String::as_str)
        .collect::<Vec<_>>();
    let ranges = resolveIntervals(&intervals, args, dictionary)?;
    let mut filters = makeReadFilter(args, &["WellformedReadFilter"])?;
    let mut filter = read_dict
        .map(|dict| ReadFilter::fromList(&mut filters, dict))
        .transpose()?;
    let mut counts = BTreeMap::<[u8; 3], [u64; 3]>::new();
    let result = (|| -> HtsResult<()> {
        let track = variants.first_mut().ok_or("Missing variant input")?;
        for range in ranges {
            let contig = range.getContig();
            let length = reference
                .getSequenceDictionary()?
                .getSequence(contig)
                .ok_or("Unknown reference contig")?
                .getSequenceLength();
            let mut first = range.getStart();
            loop {
                let last = first.saturating_add(65535).min(range.getEnd());
                let left = (first - 1).max(1);
                let right = last.saturating_add(1).min(length);
                let bases = reference.getBases(contig, left, right)?;
                let mut delta = vec![[0; 2]; (last - first) as usize + 2];
                for variant in track.getValues(contig, left, right, 0)? {
                    mark(
                        &mut delta,
                        1,
                        first,
                        last,
                        variant.getStart(),
                        variant.getEnd(),
                    );
                }
                if let (Some(source), Some(dict), Some(predicate)) =
                    (&mut reads, read_dict, &mut filter)
                {
                    if let Some(seq) = dict.getSequence(contig) {
                        let query = [QueryInterval::new(seq.getSequenceIndex(), left, right)
                            .map_err(user)?];
                        source.setTraversalBounds(&query, false)?;
                        for item in source.iteratorForIntervals(&query)? {
                            let read = item?;
                            if predicate.test(&read)? {
                                mark(
                                    &mut delta,
                                    0,
                                    first,
                                    last,
                                    read.getAlignmentStart(),
                                    read.getAlignmentEnd().map_err(user)?,
                                );
                            }
                        }
                    }
                }
                let mut active = [0_i64; 2];
                for position in first..=last {
                    let offset = (position - left) as usize;
                    let window = &bases[offset.saturating_sub(1)..(offset + 2).min(bases.len())];
                    let mut key = [0; 3];
                    key[..window.len()].copy_from_slice(window);
                    let count = counts.entry(key).or_default();
                    count[0] += 1;
                    for i in 0..2 {
                        active[i] += delta[(position - first) as usize][i];
                        count[i + 1] += u64::from(active[i] > 0);
                    }
                }
                if last == range.getEnd() {
                    break;
                }
                first = last + 1;
            }
        }
        Ok(())
    })();
    let read_close = reads.as_mut().map_or(Ok(()), ReadsPathDataSource::close);
    result
        .and(read_close)
        .and(close_tracks(&mut variants))
        .and(reference.close())?;
    let mut out = io::stdout().lock();
    for (key, [seen, reads, variants]) in counts {
        let label = std::str::from_utf8(&key)
            .map_err(user)?
            .trim_end_matches('\0');
        writeln!(
            out,
            "{label} Seen: {seen} Reads {reads} Variants {variants}"
        )
        .map_err(user)?;
    }
    writeln!(out, "Tool returned:\n0").map_err(user)
}
