//! Local ReadsSparkSource backed by RuHTSJDK. For count reductions the
//! partition order is immaterial. Retain record boundaries, query intervals
//! and filter semantics while parallelizing the single-use BAM decoder.
#![allow(non_snake_case)]
use crate::{
    failure::{Failure, HtsResult},
    read_walker_native::{open_reader, Filter},
    simple_interval::SimpleInterval,
    variant_walker::native::user,
};
use ruhtsjdk::htsjdk::{
    io::{HtsPath, IOPath},
    samtools::{FactorySamReader, QueryInterval, SAMFileHeader, SAMRecord, SamReader},
};
use rupicard_barclay::argparser::command_line_argument_parser::ParsedArguments;
use std::{path::Path, sync::Arc};

pub(crate) struct ReadsSparkSource {
    reader: FactorySamReader<'static>,
    header: Arc<SAMFileHeader>,
    pub(crate) isCram: bool,
    tasks: usize,
}

impl ReadsSparkSource {
    pub(crate) fn new(
        input: &str,
        args: &ParsedArguments,
        reference: Option<&Path>,
        workers: usize,
        splitSize: i32,
    ) -> HtsResult<Self> {
        let spec = HtsPath::new(input).map_err(user)?;
        let path = spec.toPath().map_err(user)?;
        if !path.exists() {
            return Err(user(format!(
                "Failed to read bam header from {input}\n Caused by:File {input} does not exist"
            )));
        }
        let tasks = if splitSize > 0 {
            workers.min(
                path.metadata()
                    .map_err(user)?
                    .len()
                    .div_ceil(splitSize as u64) as usize,
            )
        } else {
            workers
        };
        let reader = open_reader(
            input,
            args.get("read-index"),
            reference,
            args.get("read-validation-stringency").unwrap_or("SILENT"),
            true,
        )?;
        let header = reader
            .getSharedFileHeader()
            .ok_or_else(|| user("Missing alignment header."))?;
        // GATKSparkTool.createHeaderMerger is used even for one alignment
        // file. The merged RG order determines both row and histogram
        // column order in multi-sample metrics.
        let header = crate::gatk_tool_native::createHeaderMerger(vec![header])?.sharedHeader();
        Ok(Self {
            reader,
            header,
            isCram: spec.isCram(),
            tasks,
        })
    }

    pub(crate) fn getHeader(&self) -> &SAMFileHeader {
        &self.header
    }

    pub(crate) fn getParallelReads(
        self,
        filters: Vec<(Filter<'_>, bool)>,
        intervals: Option<&[SimpleInterval]>,
        unmapped: bool,
        map: impl Fn(&SAMRecord) -> HtsResult<i64>,
    ) -> HtsResult<i64> {
        let mut count = 0i64;
        self.forEachRead(filters, intervals, unmapped, |read| {
            count = count.wrapping_add(map(read)?);
            Ok(())
        })?;
        Ok(count)
    }

    pub(crate) fn forEachRead(
        mut self,
        mut filters: Vec<(Filter<'_>, bool)>,
        intervals: Option<&[SimpleInterval]>,
        unmapped: bool,
        mut accept: impl FnMut(&SAMRecord) -> HtsResult<()>,
    ) -> HtsResult<()> {
        filters.retain(|(f, inverted)| *inverted || !matches!(f, Filter::AllowAll));
        for (filter, inverted) in &mut filters {
            filter.set_header(*inverted)?;
        }
        let dict = self.header.getSequenceDictionary();
        let mut queries = intervals
            .unwrap_or_default()
            .iter()
            .map(|interval| {
                QueryInterval::new(
                    dict.getSequenceIndex(interval.getContig()),
                    interval.getStart(),
                    interval.getEnd(),
                )
                .map_err(user)
            })
            .collect::<HtsResult<Vec<_>>>()?;
        let regions = QueryInterval::optimizeIntervals(&mut queries);
        if intervals.is_none() {
            self.reader
                .prepare_sequential_bam_scan(self.tasks.saturating_sub(1));
        } else {
            self.reader.prepare_packed_bam_queries();
        }
        for unplaced in [false, true] {
            if unplaced && !unmapped || !unplaced && intervals.is_some() && regions.is_empty() {
                continue;
            }
            let stream = if unplaced {
                self.reader.queryUnmapped()
            } else if intervals.is_none() {
                self.reader.iterator()
            } else {
                self.reader.query(&regions, false)
            }
            .map_err(user)?;
            'records: for result in stream {
                let read = result.map_err(|e| Failure(3, e.to_string()))?;
                for (filter, inverted) in &mut filters {
                    if filter.test(&read, dict, *inverted)? == *inverted {
                        continue 'records;
                    }
                }
                accept(&read)?;
            }
        }
        self.reader.close().map_err(user)
    }
}
