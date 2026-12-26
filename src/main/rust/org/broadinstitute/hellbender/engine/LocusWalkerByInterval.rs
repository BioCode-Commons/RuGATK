//! LocusWalkerByInterval tracks the unmerged intervals while the reader
//! traverses their union. Excluded loci never start or update an interval.
#![allow(non_snake_case)]
use crate::{
    copy_number_argument_validation_utils::integer,
    failure::HtsResult,
    required_interval_argument_collection::collectionWithFiles,
    simple_interval::SimpleInterval,
    variant_walker::{native::user, parse_traversal_interval},
};
use ruhtsjdk::htsjdk::samtools::SAMSequenceDictionary;
use rupicard_barclay::argparser::command_line_argument_parser::ParsedArguments;
use std::collections::{BTreeMap, HashMap};

pub(crate) struct LocusWalkerByInterval {
    intervals: Vec<SimpleInterval>,
    sequence: HashMap<String, i32>,
    next: usize,
    active: Vec<usize>,
}

impl LocusWalkerByInterval {
    pub(crate) fn getIntervalObjectsToQueryOver(
        args: &ParsedArguments, dictionary: &SAMSequenceDictionary,
    ) -> HtsResult<Self> {
        let mut sequence = HashMap::new();
        let mut lengths = BTreeMap::new();
        for (i, item) in dictionary.getSequences().iter().enumerate() {
            if let Some(name) = item.getSequenceName() {
                lengths.insert(name.to_owned(), item.getSequenceLength());
                sequence.insert(name.to_owned(), i as i32);
            }
        }
        let specs = args.values("intervals").iter().map(String::as_str).collect::<Vec<_>>();
        let files = collectionWithFiles(&specs, args, dictionary)?;
        let padding = integer(args, "interval-padding", 0)?.max(0);
        let mut intervals = Vec::new();
        let mut add = |spec: &str| -> HtsResult<()> {
            if spec == "unmapped" { return Ok(()); }
            let r = parse_traversal_interval(spec, &lengths).map_err(user)?;
            let name = r.getContig();
            let start = r.getStart().saturating_sub(padding).max(1);
            let end = r.getEnd().saturating_add(padding).min(lengths[name]);
            intervals.push(SimpleInterval::new(Some(name), start, end).map_err(user)?);
            Ok(())
        };
        for spec in files.intervalStrings {
            if let Some(rows) = files.expandedFiles.get(spec) {
                for row in rows { add(row)?; }
            } else {
                add(spec)?;
            }
        }
        intervals.sort_by_key(|r| (sequence[r.getContig()], r.getStart(), r.getEnd()));
        intervals.dedup();
        Ok(Self { intervals, sequence, next: 0, active: Vec::new() })
    }

    pub(crate) fn apply(
        &mut self, contig: &str, position: i32,
        mut onIntervalEnd: impl FnMut(usize, &SimpleInterval) -> HtsResult<()>,
    ) -> HtsResult<&[usize]> {
        let mut i = 0;
        while i < self.active.len() {
            let key = self.active[i];
            let r = &self.intervals[key];
            if r.getContig() == contig && r.getEnd() >= position {
                i += 1;
            } else {
                onIntervalEnd(key, r)?;
                self.active.remove(i);
            }
        }
        while let Some(r) = self.intervals.get(self.next) {
            if r.getContig() == contig {
                if r.getStart() > position { break; }
                if r.getEnd() >= position { self.active.push(self.next); }
            } else if self.sequence[r.getContig()] > self.sequence[contig] {
                break;
            }
            self.next += 1;
        }
        Ok(&self.active)
    }

    pub(crate) fn finish(
        &mut self, mut onIntervalEnd: impl FnMut(usize, &SimpleInterval) -> HtsResult<()>,
    ) -> HtsResult<()> {
        for key in self.active.drain(..) { onIntervalEnd(key, &self.intervals[key])?; }
        Ok(())
    }
}
