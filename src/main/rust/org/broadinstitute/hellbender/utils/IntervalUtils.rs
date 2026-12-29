//! Locatable formatting and contig-bound clipping from GATK 4.7.0.0.
#![allow(non_snake_case)]
use crate::simple_interval::{IntervalError, Locatable, SimpleInterval};
use ruhtsjdk::htsjdk::samtools::SAMSequenceDictionary;

/// Preserve both interpretations of a name containing a colon. The complete
/// name takes precedence over an invalid suffix, but not over a valid range.
pub fn getResolvedIntervals(
    intervalQueryString: &str,
    sequenceDictionary: &SAMSequenceDictionary,
) -> Result<Vec<SimpleInterval>, IntervalError> {
    if intervalQueryString.is_empty() {
        return Err(IntervalError::invalid("intervalQueryString should not be empty"));
    }
    let mut resolved = Vec::new();
    if let Some(record) = sequenceDictionary.getSequence(intervalQueryString) {
        resolved.push(SimpleInterval::new(
            Some(intervalQueryString), 1, record.getSequenceLength(),
        )?);
    }
    let Some((name, suffix)) = intervalQueryString.rsplit_once(':') else {
        return Ok(resolved);
    };
    let Some(record) = sequenceDictionary.getSequence(name) else {
        return Ok(resolved);
    };
    let parse = |s: &str| SimpleInterval::parsePositionThrowOnFailure(Some(s));
    let positions = if let Some(start) = suffix.strip_suffix('+') {
        parse(start).map(|a| (a, record.getSequenceLength()))
    } else if let Some((start, end)) = suffix.rsplit_once('-') {
        parse(start).and_then(|a| parse(end).map(|b| (a, b)))
    } else {
        parse(suffix).map(|a| (a, a))
    };
    match positions {
        Ok((start, end)) => {
            if resolved.is_empty() || SimpleInterval::isValid(Some(name), start, end) {
                resolved.push(SimpleInterval::new(Some(name), start, end)?);
            }
        }
        Err(err) if resolved.is_empty() || err.class != "java.lang.NumberFormatException" => {
            return Err(err);
        }
        Err(_) if crate::command_line_program_native::warnEnabled() => {
            let prefix = record.getSequenceName().unwrap_or("null");
            eprintln!("WARN  IntervalUtils - The query interval string \"{intervalQueryString}\" is interpreted as a query against the contig named \"{intervalQueryString}\", but may have been intended as an (accidentally malformed) query against the contig named \"{prefix}\"");
        }
        Err(_) => {}
    }
    Ok(resolved)
}

pub fn locatableToString(interval: Option<&dyn Locatable>) -> Result<String, IntervalError> {
    let interval = interval.ok_or_else(IntervalError::null)?;
    Ok(format!(
        "{}:{}-{}",
        interval.getContig().unwrap_or("null"),
        interval.getStart(),
        interval.getEnd()
    ))
}

pub fn trimIntervalToContig(
    contig: Option<&str>,
    start: i32,
    stop: i32,
    contig_length: i32,
) -> Result<Option<SimpleInterval>, IntervalError> {
    let contig = contig.ok_or_else(IntervalError::null)?;
    if contig_length < 1 {
        return Err(IntervalError::invalid(format!(
            "contigLength should be at least 1 but was {contig_length}"
        )));
    }
    let bounded_start = start.max(1);
    let bounded_stop = stop.min(contig_length);
    if bounded_start > contig_length || bounded_stop < 1 {
        Ok(None)
    } else {
        SimpleInterval::new(Some(contig), bounded_start, bounded_stop).map(Some)
    }
}

/// The Java argument is a list. Iterate it separately for null checks, contig
/// validation, and bounds so that a later null takes precedence over mixed contigs.
pub fn getSpanningInterval<'a>(
    locations: Option<impl Iterator<Item = Option<&'a dyn Locatable>> + Clone>,
) -> Result<Option<SimpleInterval>, IntervalError> {
    let locations = locations.ok_or_else(IntervalError::null)?;
    if locations.clone().any(|loc| loc.is_none()) {
        return Err(IntervalError::invalid("locations must not contain a null"));
    }
    let sites = locations.flatten();
    let Some(first) = sites.clone().next() else {
        return Ok(None);
    };
    let contig = first.getContig();
    let mut distinct = Vec::new();
    for loc in sites.clone().skip(1) {
        let name = loc.getContig();
        if name != contig && !distinct.contains(&name) {
            distinct.push(name);
        }
    }
    if !distinct.is_empty() {
        let names = std::iter::once(contig)
            .chain(distinct)
            .map(|name| name.unwrap_or("null"))
            .collect::<Vec<_>>();
        return Err(IntervalError::invalid(format!(
            "found different contigs from inputs:[{}]",
            names.join(", ")
        )));
    }
    let start = sites.clone().map(Locatable::getStart).min().unwrap();
    let end = sites.map(Locatable::getEnd).max().unwrap();
    SimpleInterval::new(contig, start, end).map(Some)
}

pub(crate) use equivalence::equateIntervals;

mod equivalence {
    use crate::{failure::{Failure, HtsResult as Result}, genome_loc::GenomeLoc};

    pub(crate) fn equateIntervals(
        master: Vec<GenomeLoc>,
        test: Vec<GenomeLoc>,
        mut render: impl FnMut(GenomeLoc) -> Result<String>,
    ) -> Result<Option<String>> {
        // The Java iterator consumes a test head even if it covers more bases than the master.
        let mut master = std::collections::VecDeque::from(master);
        let mut test = test.into_iter();
        while let Some(master_head) = master.pop_front() {
            let test_head = test
                .next()
                .ok_or_else(|| Failure(3, "java.util.NoSuchElementException".into()))?;
            if !test_head.overlapsP(master_head) {
                return Ok(Some(format!(
                    "Incompatible locs detected masterHead={}, testHead={}",
                    render(master_head)?,
                    render(test_head)?
                )));
            }
            for part in master_head.subtract(test_head) {
                master.push_front(part);
            }
        }
        test.next()
            .map(|head| {
                Ok(format!(
                    "Remaining elements found in test: first={}",
                    render(head)?
                ))
            })
            .transpose()
    }
}

// The sharding iterator validates the size before computing an offset.
// Coordinates use Java int arithmetic, including overflow at contig ends.
pub fn shardIndex(oneBasedOffset: i32, shardSize: i32) -> i32 {
    oneBasedOffset.wrapping_sub(1).wrapping_div(shardSize)
}

pub fn beginOfShard(shardIndex: i32, shardSize: i32) -> i32 {
    shardIndex.wrapping_mul(shardSize).wrapping_add(1)
}

pub fn endOfShard(shardIndex: i32, shardSize: i32) -> i32 {
    beginOfShard(shardIndex.wrapping_add(1), shardSize).wrapping_sub(1)
}

#[path = "IntervalUtils/assembly.rs"]
pub mod assembly;
