//! Model-interval padding used by the gCNV defragmenter.
#![allow(non_snake_case)]
use crate::{
    failure::HtsResult, simple_interval::SimpleInterval, sv_call_record::ActiveCall as Call,
    sv_call_record_utils::state, variant_walker::native::user,
};
use ruhtsjdk::htsjdk::{
    io::{HtsPath, IOPath},
    samtools::{util::Locatable, SAMSequenceDictionary as Dict},
    tribble::{
        bed::BEDCodec, AbstractFeatureReader, AsciiFeatureCodec, IntervalList::IntervalListCodec,
    },
    variant::vcf::{VCFFileReader, VCFReader},
};
use std::collections::{BTreeMap, HashMap};
type Key = (i32, i32, i32);
pub(crate) struct BinnedCNVLinkage {
    coverageIntervals: Vec<Key>,
    genomicCoordinatesToBinIndexMap: BTreeMap<Key, usize>,
    order: HashMap<String, i32>,
}

fn index(dict: &Dict, name: &str) -> HtsResult<i32> {
    let index = dict.getSequenceIndex(name);
    if index < 0 {
        return Err(user(format!("Badly formed genome unclippedLoc: Contig {name} given as location, but this contig isn't present in the Fasta sequence dictionary")));
    }
    Ok(index)
}
fn features<C: AsciiFeatureCodec>(spec: &str, codec: C, dict: &Dict) -> HtsResult<Vec<Key>> {
    let mut reader =
        AbstractFeatureReader::getFeatureReaderWithRequirement(spec, codec, false).map_err(user)?;
    let mut bins = Vec::new();
    for item in reader.iterator().map_err(user)? {
        let item = item.map_err(user)?;
        let name = item
            .getContig()
            .ok_or_else(|| user("Missing interval contig"))?;
        bins.push((index(dict, name)?, item.getStart(), item.getEnd()));
    }
    reader.close().map_err(user)?;
    Ok(bins)
}
fn featureFileToIntervals(spec: &str, dict: &Dict) -> HtsResult<Vec<Key>> {
    let input = HtsPath::new(spec).map_err(user)?;
    let path = input.toPath().map_err(user)?;
    if !path.try_exists().map_err(user)? {
        return Err(user(format!(
            "Couldn't read file {}. Error was: It doesn't exist.",
            input.getURI()
        )));
    }
    let lower = spec.to_ascii_lowercase();
    let suffix = lower
        .strip_suffix(".gz")
        .or_else(|| lower.strip_suffix(".bgz"))
        .unwrap_or(&lower);
    if suffix.ends_with(".bed") {
        features(spec, BEDCodec::new(), dict)
    } else if suffix.ends_with(".interval_list") {
        features(spec, IntervalListCodec::new(), dict)
    } else if suffix.ends_with(".vcf") || suffix.ends_with(".bcf") {
        let mut reader = VCFFileReader::withRequirement(path, false).map_err(user)?;
        let mut bins = Vec::new();
        for record in reader.iterator().map_err(user)? {
            let item = record.map_err(user)?;
            bins.push((
                index(dict, item.getContig())?,
                item.getStart(),
                item.getEnd(),
            ));
        }
        reader.close().map_err(user)?;
        Ok(bins)
    } else {
        Err(user(
            "Model calling intervals require a local BED, interval list, VCF or BCF file",
        ))
    }
}
// Match the input-order sweep in IntervalUtils.mergeListsBySetOperator.
// Equal ends advance the traversal interval, not the model bin.
fn intersection(coverage: Vec<Key>, traversal: Vec<Key>) -> HtsResult<Vec<Key>> {
    if coverage.is_empty() {
        return Ok(traversal);
    }
    if traversal.is_empty() {
        return Ok(coverage);
    }
    let (mut i, mut j) = (0, 0);
    let mut result = Vec::new();
    while i < coverage.len() && j < traversal.len() {
        let (c, a, b) = coverage[i];
        let (t, x, y) = traversal[j];
        if (t, y) < (c, a) {
            j += 1;
        } else if (c, b) < (t, x) {
            i += 1;
        } else {
            result.push((c, a.max(x), b.min(y)));
            if b < y {
                i += 1;
            } else {
                j += 1;
            }
        }
    }
    if result.is_empty() {
        return Err(user("There was an empty intersection"));
    }
    Ok(result)
}
impl BinnedCNVLinkage {
    pub(crate) fn new(
        spec: &str,
        dict: &Dict,
        reference: &Dict,
        ranges: &[SimpleInterval],
    ) -> HtsResult<Self> {
        let coverage = featureFileToIntervals(spec, dict)?;
        // Without -L the reference, not the driving VCF, supplies all intervals.
        let traversal = if ranges.is_empty() {
            reference
                .getSequences()
                .iter()
                .map(|s| {
                    let name = s
                        .getSequenceName()
                        .ok_or_else(|| user("Missing reference contig"))?;
                    Ok((index(dict, name)?, 1, s.getSequenceLength()))
                })
                .collect::<HtsResult<Vec<Key>>>()?
        } else {
            ranges
                .iter()
                .map(|r| Ok((index(dict, r.getContig())?, r.getStart(), r.getEnd())))
                .collect::<HtsResult<Vec<Key>>>()?
        };
        let coverageIntervals = intersection(coverage, traversal)?;
        let genomicCoordinatesToBinIndexMap = coverageIntervals
            .iter()
            .enumerate()
            .map(|(i, k)| (*k, i))
            .collect();
        let order = dict
            .getSequences()
            .iter()
            .filter_map(|s| {
                s.getSequenceName()
                    .map(|name| (name.to_owned(), dict.getSequenceIndex(name)))
            })
            .collect();
        Ok(Self {
            coverageIntervals,
            genomicCoordinatesToBinIndexMap,
            order,
        })
    }

    pub(crate) fn getPaddedRecordInterval(
        &self,
        call: &Call,
        length: i32,
        padding: f64,
    ) -> HtsResult<(i32, i32)> {
        let contig = call.site.getContig();
        let start = call.site.getStart();
        let end = call.positionB;
        let index = self.order.get(contig).copied().ok_or("Missing contig")?;
        let map = &self.genomicCoordinatesToBinIndexMap;
        let (_,a)=map.range((index,start,start)..).next().ok_or_else(||state(format!("Call start {contig}:{start} for  call at {contig}:{start}-{end} not found in model call intervals.")))?;
        let (_,b)=map.range(..=(index,end,end)).next_back().ok_or_else(||state(format!("Call end {contig}:{end} for call at {contig}:{start}-{end} not found in model call intervals.")))?;
        if b < a {
            return Err(state(format!("Copy number call at {contig}:{start}-{end} does not align with supplied model calling intervals. Use the filtered intervals input from GermlineCNVCaller for this cohort/model.")));
        }
        let x = (b - a + 1) as f64 * padding;
        let pad = (if x - x.floor() >= 0.5 {
            x.floor() + 1.0
        } else {
            x.floor()
        }) as i64 as i32;
        let first = (*a as i32).wrapping_sub(pad).max(0) as usize;
        let last = (*b as i32).wrapping_add(pad).min(map.len() as i32 - 1) as usize;
        let p = self
            .coverageIntervals
            .get(first)
            .ok_or_else(|| state("Padded model start outside coverage intervals"))?;
        let q = self
            .coverageIntervals
            .get(last)
            .ok_or_else(|| state("Padded model end outside coverage intervals"))?;
        Ok((
            (if p.0 == index { p.1 } else { start }).max(1),
            (if q.0 == index { q.2 } else { end }).min(length),
        ))
    }
}
