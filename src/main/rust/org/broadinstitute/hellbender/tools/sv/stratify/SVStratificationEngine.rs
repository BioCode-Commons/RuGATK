//! SVStratificationEngine and Stratum. Merging the track union once at load
//! gives the same fraction and endpoint tests without sorting at each site.
#![allow(non_snake_case)]
use crate::{
    failure::{Failure, HtsResult},
    gatksv_vcf_constants::StructuralVariantAnnotationType as Type,
    queryname_sam::exception,
    simple_interval::SimpleInterval,
    sv_call_record::SVCallRecord,
    sv_call_record_utils::{argument, parseType, state},
    sv_stratification_arguments::SVStratificationEngineArgumentsCollection as Thresholds,
    table_reader_native::{DataLine, TableReader},
};
use rupicard_jdk::java::lang::{integer::parseInt, j_str::JStr};
use std::{
    collections::{HashMap, HashSet},
    path::Path,
    sync::Arc,
};

#[track_caller]
pub(crate) fn gatk(message: impl std::fmt::Display) -> Failure {
    exception(
        "org.broadinstitute.hellbender.exceptions.GATKException",
        message,
    )
}
type Track = HashMap<String, Vec<(i32, i32)>>;

pub(crate) struct SVStratificationEngine {
    strata: Vec<Stratum>,
}
struct Stratum {
    name: String,
    svType: Type,
    minSize: i32,
    maxSize: i32,
    intervals: Option<Arc<Track>>,
}

fn null(v: &str) -> bool {
    matches!(v, "-1" | "" | "NULL" | "NA")
}
fn parseIntegerMaybeNull(val: &str) -> HtsResult<Option<i32>> {
    if null(val) {
        return Ok(None);
    }
    parseInt(&JStr::from(val)).map(Some).map_err(|_| {
        exception(
            "java.lang.NumberFormatException",
            format!("For input string: \"{val}\""),
        )
    })
}
fn merged(tracks: &HashMap<String, Vec<SimpleInterval>>, names: &[&str]) -> HtsResult<Arc<Track>> {
    let mut out = Track::new();
    for name in names {
        let rows = tracks
            .get(*name)
            .ok_or_else(|| gatk(format!("Could not find track with name {name}")))?;
        for row in rows {
            out.entry(row.getContig().to_owned())
                .or_default()
                .push((row.getStart(), row.getEnd()));
        }
    }
    for spans in out.values_mut() {
        spans.sort_unstable();
        let mut used = 0;
        for i in 0..spans.len() {
            let (start, end) = spans[i];
            if used > 0 && spans[used - 1].1.saturating_add(1) >= start {
                spans[used - 1].1 = spans[used - 1].1.max(end);
            } else {
                spans[used] = (start, end);
                used += 1;
            }
        }
        spans.truncate(used);
    }
    Ok(Arc::new(out))
}
impl SVStratificationEngine {
    pub(crate) fn create(
        tracks: &HashMap<String, Vec<SimpleInterval>>,
        path: &Path,
    ) -> HtsResult<Self> {
        let mut table = TableReader::new(path).map_err(|e| {
            if e.0 == 2 && e.1.starts_with("Encountered an IO exception") {
                let mut failure = gatk("IO error while reading config table");
                if let Err(error) = path.metadata() {
                    let kind = match error.kind() {
                        std::io::ErrorKind::NotFound => Some("NoSuchFileException"),
                        std::io::ErrorKind::PermissionDenied => Some("AccessDeniedException"),
                        _ => None,
                    };
                    if let Some(kind) = kind {
                        failure.1.push_str(&format!("\nCaused by: java.nio.file.{kind}: {}", path.display()));
                    }
                }
                failure
            } else {
                e
            }
        })?;
        table.checkColumns(&["NAME", "SVTYPE", "MIN_SIZE", "MAX_SIZE", "TRACKS"])?;
        let mut unions = HashMap::<String, Arc<Track>>::new();
        let mut names = HashSet::new();
        // Parse and validate each row before reading the next one. The
        // first invalid stratum controls the error even in a malformed table.
        let strata = table.toList(|line| {
            let (name, svType, min, max, raw) = Self::parseTableLine(line)?;
            let intervals = if null(&raw) || raw.bytes().all(|b| b == b',') {
                None
            } else if let Some(u) = unions.get(&raw) {
                Some(u.clone())
            } else {
                let key: Vec<_> = raw.trim_end_matches(',').split(',').collect();
                let union = merged(tracks, &key)?;
                unions.insert(raw, union.clone());
                Some(union)
            };
            if matches!((min,max),(Some(lo),Some(hi)) if hi<=lo) {
                return Err(argument("Min size must be strictly less than max size"));
            }
            if max.is_some_and(|x| x < 0) {
                return Err(argument("Max size cannot be less than 0"));
            }
            if max == Some(i32::MAX) {
                return Err(argument("Max size 2147483647 is reserved"));
            }
            if min.is_some_and(|x| x < 0) {
                return Err(argument("Min size cannot be less than 0"));
            }
            if matches!(svType, Type::BND | Type::CTX) && (min.is_some() || max.is_some()) {
                return Err(argument(format!(
                    "BND/CTX categories cannot have min or max size ({name})"
                )));
            }
            if !names.insert(name.clone()) {
                return Err(gatk(format!("Encountered duplicate name {name}")));
            }
            Ok(Stratum {
                name,
                svType,
                minSize: min.unwrap_or(i32::MIN),
                maxSize: max.unwrap_or(i32::MAX),
                intervals,
            })
        })?;
        Ok(Self { strata })
    }
    fn parseTableLine(
        line: DataLine<'_>,
    ) -> HtsResult<(String, Type, Option<i32>, Option<i32>, String)> {
        let t = parseType(line.get("SVTYPE")?)?;
        Ok((
            line.get("NAME")?.to_owned(),
            t,
            parseIntegerMaybeNull(line.get("MIN_SIZE")?)?,
            parseIntegerMaybeNull(line.get("MAX_SIZE")?)?,
            line.get("TRACKS")?.to_owned(),
        ))
    }
    pub(crate) fn getStrata(&self) -> impl Iterator<Item = &str> {
        self.strata.iter().map(|s| s.name.as_str())
    }
    pub(crate) fn getMatches<'a>(
        &'a self,
        record: &SVCallRecord,
        limits: &Thresholds,
        found: &mut Vec<&'a str>,
    ) -> HtsResult<()> {
        found.clear();
        for s in &self.strata {
            if s.svType == record.svType
                && s.matchesSize(record.length)
                && s.matchesTracks(record, limits)?
            {
                found.push(&s.name);
            }
        }
        Ok(())
    }
}
impl Stratum {
    fn matchesSize(&self, length: Option<i32>) -> bool {
        match length {
            Some(n) => n >= self.minSize && n < self.maxSize,
            None => self.minSize == i32::MIN && self.maxSize == i32::MAX,
        }
    }
    fn matchesTracks(&self, r: &SVCallRecord, l: &Thresholds) -> HtsResult<bool> {
        if !(0.0..=1.0).contains(&l.overlapFraction) {
            return Err(state("Overlap fraction threshold NaN must be on [0, 1]"));
        }
        if l.overlapFraction == 0.0 && l.numBreakpointOverlaps == 0 {
            return Err(state(
                "Overlap fraction and overlapping breakpoints thresholds cannot both be 0",
            ));
        }
        let Some(track) = &self.intervals else {
            return Ok(true);
        };
        match self.svType {
            Type::CPX => Err(gatk(format!(
                "Track overlap for CPX types not currently supported ({})",
                self.name
            ))),
            Type::INS => Ok(Self::matchesTrackBreakpointOverlap(track, r, 1)),
            Type::BND | Type::CTX => Ok(Self::matchesTrackBreakpointOverlap(
                track,
                r,
                l.numBreakpointOverlapsInterchrom,
            )),
            _ => Ok(
                Self::matchesTrackOverlapFraction(track, r, l.overlapFraction)
                    && Self::matchesTrackBreakpointOverlap(track, r, l.numBreakpointOverlaps),
            ),
        }
    }
    fn matchesTrackOverlapFraction(track: &Track, r: &SVCallRecord, fraction: f64) -> bool {
        if fraction <= 0.0 {
            return true;
        }
        let Some(spans) = track.get(r.contigA) else {
            return false;
        };
        let index = spans.partition_point(|&(_, end)| end < r.positionA);
        let mut covered = 0_i64;
        for &(start, end) in &spans[index..] {
            if start > r.positionB {
                break;
            }
            covered += i64::from(end.min(r.positionB)) - i64::from(start.max(r.positionA)) + 1;
        }
        covered as f64 / f64::from(r.positionB - r.positionA + 1) >= fraction
    }
    fn matchesTrackBreakpointOverlap(track: &Track, r: &SVCallRecord, threshold: i32) -> bool {
        let overlaps = |chrom: &str, pos: i32| -> i32 {
            let Some(spans) = track.get(chrom) else {
                return 0;
            };
            let i = spans.partition_point(|&(_, end)| end < pos);
            i32::from(spans.get(i).is_some_and(|&(start, _)| start <= pos))
        };
        threshold <= 0
            || overlaps(r.contigA, r.positionA) + overlaps(&r.contigB, r.positionB) >= threshold
    }
}
