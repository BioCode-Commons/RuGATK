//! Active truth and evaluation windows for one stratum. The newly arrived
//! record is compared before expired items are removed, as in add/flush.
#![allow(non_snake_case)]
use crate::{
    canonical_sv_linkage::{getMaxClusterableStartingPosition, CanonicalLinkageResult},
    failure::HtsResult,
    sv_call_record::ActiveCall as Call,
    sv_call_record_utils::argument,
    sv_cluster_arguments::SVClusterEngineArgumentsCollection as Params,
    sv_concordance_linkage::areClusterable,
    variant_walker_base_native::internal,
};
use std::{cmp::Ordering, rc::Rc};
pub(crate) type Closest = (Rc<Call>, CanonicalLinkageResult);
pub(crate) struct ActiveClosestPair {
    pub(crate) id: u64,
    pub(crate) item: Rc<Call>,
    pub(crate) closest: Option<Closest>,
    maxClusterableStartingPosition: i32,
}
fn totalDistance(a: &Call, b: &Call) -> i32 {
    (a.site.getStart() - b.site.getStart())
        .abs()
        .wrapping_add((a.positionB - b.positionB).abs())
}
fn minDistance(a: &Call, b: &Call) -> i32 {
    (a.site.getStart() - b.site.getStart())
        .abs()
        .min((a.positionB - b.positionB).abs())
}
fn genotypeDistance(a: &Call, b: &Call) -> HtsResult<i32> {
    let mut matches = 0;
    for g in a.site.getGenotypes().iterator().map_err(internal)? {
        if let Some(t) = b.site.getGenotype(g.getSampleName()).map_err(internal)? {
            if g.sameGenotype(t) {
                matches += 1
            }
        }
    }
    Ok(-matches)
}
impl ActiveClosestPair {
    fn update(&mut self, b: &Rc<Call>, params: &Params) -> HtsResult<()> {
        let v = self.item.as_ref();
        let Some(result) = areClusterable(v, b, params)? else {
            return Ok(());
        };
        if let Some((a, _)) = &self.closest {
            let mut c = totalDistance(v, a)
                .cmp(&totalDistance(v, b))
                .then_with(|| minDistance(v, a).cmp(&minDistance(v, b)));
            if c == Ordering::Equal {
                c = genotypeDistance(v, a)?
                    .cmp(&genotypeDistance(v, b)?)
                    .then_with(|| {
                        (a.site.getID() != v.site.getID()).cmp(&(b.site.getID() != v.site.getID()))
                    })
                    .then_with(|| {
                        a.site
                            .getID()
                            .encode_utf16()
                            .cmp(b.site.getID().encode_utf16())
                    });
            }
            if c != Ordering::Greater {
                return Ok(());
            }
        }
        self.closest = Some((Rc::clone(b), result));
        Ok(())
    }
}
pub(crate) struct ClosestSVFinder {
    pub(crate) name: String,
    params: Params,
    truths: Vec<(Rc<Call>, i32)>,
    active: Vec<ActiveClosestPair>,
    last: Option<i32>,
    buckets: usize,
}
impl ClosestSVFinder {
    pub(crate) fn new(name: String, params: Params) -> Self {
        Self {
            name,
            params,
            truths: Vec::new(),
            active: Vec::new(),
            last: None,
            buckets: 16,
        }
    }
    pub(crate) fn add(
        &mut self,
        record: &Rc<Call>,
        id: u64,
        isTruth: bool,
        length: i32,
    ) -> HtsResult<()> {
        let pos = record.site.getStart();
        if self.last.is_some_and(|p| p > pos) {
            return Err(argument("Items must be added in dictionary-sorted order"));
        }
        self.last = Some(pos);
        let last = getMaxClusterableStartingPosition(record, &self.params, length);
        if isTruth {
            self.truths.push((Rc::clone(record), last));
            for pair in &mut self.active {
                pair.update(record, &self.params)?
            }
        } else {
            let mut pair = ActiveClosestPair {
                id,
                item: Rc::clone(record),
                closest: None,
                maxClusterableStartingPosition: last,
            };
            for (v, _) in &self.truths {
                pair.update(v, &self.params)?
            }
            self.active.push(pair);
            if self.active.len() > self.buckets * 3 / 4 {
                self.buckets *= 2
            }
        }
        Ok(())
    }
    pub(crate) fn flush(&mut self, force: bool, results: &mut Vec<ActiveClosestPair>) {
        if force {
            self.last = None;
            self.truths.clear();
            results.append(&mut self.active);
        } else if let Some(start) = self.last {
            self.truths.retain(|(_, end)| *end >= start);
            results.extend(
                self.active
                    .extract_if(.., |v| v.maxClusterableStartingPosition < start),
            );
        }
        // HashMap<Long,...> visits buckets in ascending order. Stable
        // insertion order within a bucket also controls VCF position ties.
        results.sort_by_key(|pair| {
            let key = (pair.id ^ (pair.id >> 32)) as u32;
            (key ^ (key >> 16)) as usize & (self.buckets - 1)
        });
    }
}
