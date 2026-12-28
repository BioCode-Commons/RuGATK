//! IntervalArgumentCollection for dictionary-backed variant and reference inputs.
#![allow(non_snake_case)]
use crate::{
    failure::{Failure, HtsResult},
    genome_loc_sorted_set_native::{createSetFromSequenceDictionary, subtractRegions},
    simple_interval::SimpleInterval,
    variant_walker::{
        native::{invalid_interval, set_once, user},
        parse_traversal_interval,
    },
};
use ruhtsjdk::htsjdk::{samtools::SAMSequenceDictionary, variant::vcf::VCFHeader};
use std::collections::BTreeMap;

#[derive(Default)]
pub(crate) struct IntervalArgumentCollection<'a> {
    pub intervalStrings: Vec<&'a str>,
    // Keep original argument names (including empty files) for diagnostics.
    pub(crate) expandedFiles: BTreeMap<&'a str, Vec<String>>,
    pub(crate) warnOnUnknownLength: bool,
    excludeIntervalStrings: Vec<&'a str>,
    intervalSetRule: Option<&'a str>,
    intervalMergingRule: Option<&'a str>,
    intervalPadding: Option<&'a str>,
    intervalExclusionPadding: Option<&'a str>,
}

impl<'a> IntervalArgumentCollection<'a> {
    pub fn argument(&mut self, name: &str, value: &'a str) -> HtsResult<()> {
        match name {
            "XL" | "exclude-intervals" => {
                self.excludeIntervalStrings.push(value);
                Ok(())
            }
            "isr" | "interval-set-rule" => set_once(&mut self.intervalSetRule, name, value),
            "imr" | "interval-merging-rule" => set_once(&mut self.intervalMergingRule, name, value),
            "ip" | "interval-padding" => set_once(&mut self.intervalPadding, name, value),
            "ixp" | "interval-exclusion-padding" => {
                set_once(&mut self.intervalExclusionPadding, name, value)
            }
            _ => Err(format!("{name} is not a recognized option").into()),
        }
    }
    pub fn intervalsSpecified(&self) -> bool {
        !self.intervalStrings.is_empty() || !self.excludeIntervalStrings.is_empty()
    }
    pub fn parseIntervals(&self, header: &VCFHeader) -> HtsResult<Vec<SimpleInterval>> {
        self.parseWithDictionary(|| {
            header
                .getSequenceDictionary()
                .map_err(user)?
                .ok_or_else(|| user("No sequence dictionary for intervals"))
        })
        .map(|(ranges, _)| ranges)
    }
    #[cfg(feature = "jvm-free")]
    pub fn getTraversalParameters(
        &self,
        reference: &SAMSequenceDictionary,
    ) -> HtsResult<Vec<SimpleInterval>> {
        self.getReadTraversalParameters(reference)
            .map(|(ranges, _)| ranges)
    }
    #[cfg(feature = "jvm-free")]
    pub(crate) fn getReadTraversalParameters(
        &self,
        reference: &SAMSequenceDictionary,
    ) -> HtsResult<(Vec<SimpleInterval>, bool)> {
        let bounds = self.parseWithDictionary(|| Ok(reference))?;
        if self.intervalsSpecified() {
            Ok(bounds)
        } else {
            Ok((createSetFromSequenceDictionary(reference)?, false))
        }
    }
    fn parseWithDictionary<D: std::borrow::Borrow<SAMSequenceDictionary>>(
        &self,
        get: impl FnOnce() -> HtsResult<D>,
    ) -> HtsResult<(Vec<SimpleInterval>, bool)> {
        // IntervalUtils.loadIntervals only pads if the supplied integer is positive.
        let padding = |raw: Option<&str>| {
            raw.unwrap_or("0")
                .parse::<i32>()
                .map(|n| n.max(0))
                .map_err(|_| Failure(1, "Expected integer interval padding".into()))
        };
        let ip = padding(self.intervalPadding)?;
        let ixp = padding(self.intervalExclusionPadding)?;
        let intersection = match self.intervalSetRule.unwrap_or("UNION") {
            "UNION" => false,
            "INTERSECTION" => true,
            rule => return Err(Failure(1, format!("Invalid interval set rule {rule}"))),
        };
        let adjacent = match self.intervalMergingRule.unwrap_or("ALL") {
            "ALL" => 1,
            "OVERLAPPING_ONLY" => 0,
            rule => return Err(Failure(1, format!("Invalid interval merging rule {rule}"))),
        };
        self.parseBound(get, ip, ixp, intersection, adjacent)
    }

    pub(crate) fn parseBound<D: std::borrow::Borrow<SAMSequenceDictionary>>(
        &self, get: impl FnOnce() -> HtsResult<D>,
        ip: i32, ixp: i32, intersection: bool, adjacent: i32,
    ) -> HtsResult<(Vec<SimpleInterval>, bool)> {
        if !self.intervalsSpecified() {
            return Ok((Vec::new(), false));
        }
        let source = get()?;
        let dictionary = source.borrow();
        let lengths: BTreeMap<_, _> = dictionary
            .getSequences()
            .iter()
            .filter_map(|s| Some((s.getSequenceName()?.to_owned(), s.getSequenceLength())))
            .collect();
        let merge =
            |mut items: Vec<SimpleInterval>, adjacent: i32| -> HtsResult<Vec<SimpleInterval>> {
                items.sort_unstable_by_key(|v| {
                    (dictionary.getSequenceIndex(v.getContig()), v.getStart())
                });
                let mut merged: Vec<SimpleInterval> = Vec::with_capacity(items.len());
                for item in items {
                    if let Some(last) = merged.last_mut() {
                        let same = item.getContig() == last.getContig();
                        if same && item.getStart() <= last.getEnd().saturating_add(adjacent) {
                            if item.getEnd() > last.getEnd() {
                                *last = SimpleInterval::new(
                                    Some(item.getContig()),
                                    last.getStart(),
                                    item.getEnd(),
                                )
                                .map_err(user)?;
                            }
                            continue;
                        }
                    }
                    merged.push(item);
                }
                Ok(merged)
            };
        let load = |specs: &[&str],
                    pad: i32,
                    intersect: bool|
         -> HtsResult<(Vec<SimpleInterval>, bool)> {
            let mut items = Vec::new();
            let mut unmapped = false;
            for &arg in specs {
                let mut group = Vec::new();
                let mut groupUnmapped = false;
                let mut add = |spec: &str| -> HtsResult<()> {
                    let spec = spec.trim_matches(|c: char| c <= ' ');
                    if spec.eq_ignore_ascii_case("unmapped") {
                        groupUnmapped = true;
                        return Ok(());
                    }
                    let item = parse_traversal_interval(spec, &lengths)
                        .map_err(|_| invalid_interval(spec, &lengths))?;
                    if self.warnOnUnknownLength && lengths.get(item.getContig()) == Some(&0) {
                        eprintln!(
                            "WARN  GenomeLocParser - The available sequence dictionary does not contain a sequence length for contig ({}). Skipping validation of the genome loc end coordinate ({}).",
                            item.getContig(), item.getEnd()
                        );
                    }
                    if pad == 0 {
                        group.push(item);
                    } else {
                        let name = item.getContig();
                        let start = item.getStart().saturating_sub(pad).max(1);
                        let end = item.getEnd().saturating_add(pad).min(lengths[name]);
                        group.push(SimpleInterval::new(Some(name), start, end).map_err(user)?);
                    }
                    Ok(())
                };
                // Some variant walkers supply interval strings directly.
                // Keep each file together for -isr, padding and exclusion.
                let rows = self.expandedFiles.get(arg);
                #[cfg(feature = "jvm-free")]
                let expanded = if rows.is_none() {
                    crate::required_interval_argument_collection::expandFile(arg, dictionary)?
                } else {
                    None
                };
                #[cfg(feature = "jvm-free")]
                let rows = rows.or(expanded.as_ref());
                if let Some(rows) = rows {
                    for spec in rows {
                        add(spec)?;
                    }
                } else {
                    add(arg)?;
                }
                if group.is_empty() && !groupUnmapped {
                    continue;
                }
                // getIntervalsWithFlanks merges abutting padded rows within
                // a single input even if the final rule is OVERLAPPING_ONLY.
                if pad > 0 && group.len() > 1 {
                    group = merge(group, 1)?;
                }
                if intersect && (!items.is_empty() || unmapped) {
                    items = intersectLists(&group, &items, dictionary)?;
                    unmapped &= groupUnmapped;
                    if items.is_empty() && !unmapped {
                        return Err(Failure(1,format!("Argument -L, --interval-set-rule has a bad value: [{}],INTERSECTION. The specified intervals had an empty intersection",specs.join(", "))));
                    }
                } else {
                    items.extend(group);
                    unmapped |= groupUnmapped;
                }
            }
            Ok((merge(items, adjacent)?, unmapped))
        };
        let (incl, unmapped) = if self.intervalStrings.is_empty() {
            (createSetFromSequenceDictionary(dictionary)?, false)
        } else {
            load(&self.intervalStrings, ip, intersection)?
        };
        if self.excludeIntervalStrings.is_empty() {
            return Ok((incl, unmapped));
        }
        let (excluded, excludeUnmapped) = load(&self.excludeIntervalStrings, ixp, false)?;
        if excludeUnmapped {
            return Err(user("-XL unmapped is not currently supported"));
        }
        if excluded.is_empty() {
            return Ok((incl, unmapped));
        }
        let remaining = subtractRegions(incl, &excluded, dictionary)?;
        if remaining.is_empty() && !unmapped {
            return Err(Failure(1,format!("Argument -L,-XL has a bad value: [{}], [{}]. The intervals specified for exclusion with -XL removed all territory specified by -L.",self.intervalStrings.join(", "), self.excludeIntervalStrings.join(", "))));
        }
        Ok((remaining, unmapped))
    }
}

// IntervalUtils.mergeListsBySetOperator visits the newly parsed list first.
// Input order is preserved until the final sortAndMergeIntervals call.
fn intersectLists(
    one: &[SimpleInterval],
    two: &[SimpleInterval],
    dictionary: &SAMSequenceDictionary,
) -> HtsResult<Vec<SimpleInterval>> {
    let mut result = Vec::new();
    let (mut i, mut j) = (0, 0);
    while let (Some(a), Some(b)) = (one.get(i), two.get(j)) {
        let ca = dictionary.getSequenceIndex(a.getContig());
        let cb = dictionary.getSequenceIndex(b.getContig());
        if (cb, b.getEnd()) < (ca, a.getStart()) {
            j += 1;
        } else if (ca, a.getEnd()) < (cb, b.getStart()) {
            i += 1;
        } else {
            result.push(
                SimpleInterval::new(
                    Some(a.getContig()),
                    a.getStart().max(b.getStart()),
                    a.getEnd().min(b.getEnd()),
                )
                .map_err(user)?,
            );
            if a.getEnd() < b.getEnd() {
                i += 1;
            } else {
                j += 1;
            }
        }
    }
    Ok(result)
}
