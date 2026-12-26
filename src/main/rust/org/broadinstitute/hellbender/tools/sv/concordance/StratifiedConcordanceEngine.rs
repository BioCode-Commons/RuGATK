//! One active window per configured group plus a fallback group. The same
//! call is shared between its groups. Only the winning pair is serialized.
#![allow(non_snake_case)]
use crate::{
    closest_sv_finder::{ActiveClosestPair, Closest, ClosestSVFinder},
    failure::HtsResult,
    sv_call_record::{ActiveCall as Call, SVCallRecord},
    sv_call_record_utils::state,
    sv_cluster_arguments::SVClusterEngineArgumentsCollection as Params,
    sv_clustering_parameters::ClusteringParameters,
    sv_concordance_annotator::SVConcordanceAnnotator,
    sv_stratification_arguments::SVStratificationEngineArgumentsCollection as Limits,
    sv_stratification_engine::SVStratificationEngine,
    sv_stratify::DEFAULT_STRATUM,
};
use ruhtsjdk::htsjdk::variant::variantcontext::VariantContext as VC;
use std::{collections::HashMap, rc::Rc};
struct ItemTracker {
    record: Rc<Call>,
    remaining: usize,
    groups: Vec<usize>,
    best: Option<(usize, Closest)>,
}
pub(crate) struct StratifiedConcordanceEngine {
    engines: Vec<ClosestSVFinder>,
    groups: HashMap<String, usize>,
    strata: Option<SVStratificationEngine>,
    limits: Limits,
    annotator: SVConcordanceAnnotator,
    items: HashMap<u64, ItemTracker>,
    next: u64,
    contig: String,
    completed: Vec<ActiveClosestPair>,
}
impl StratifiedConcordanceEngine {
    pub(crate) fn new(
        mut config: HashMap<String, ClusteringParameters>,
        strata: Option<SVStratificationEngine>,
        limits: Limits,
        args: Params,
        annotator: SVConcordanceAnnotator,
    ) -> HtsResult<Self> {
        let names: Vec<_> = strata.iter().flat_map(|e| e.getStrata()).collect();
        if names.len() != config.len() {
            return Err(state(
                "Stratification and clustering configurations have a different number of groups.",
            ));
        }
        let mut engines = Vec::new();
        let mut groups = HashMap::new();
        for name in names {
            let params = config.remove(name).ok_or_else(|| {
                state(format!(
                    "Could not find group {name} in clustering configuration."
                ))
            })?;
            groups.insert(name.to_owned(), engines.len());
            engines.push(ClosestSVFinder::new(
                name.to_owned(),
                Params::uniform(params),
            ));
        }
        engines.push(ClosestSVFinder::new(DEFAULT_STRATUM.to_owned(), args));
        Ok(Self {
            engines,
            groups,
            strata,
            limits,
            annotator,
            items: HashMap::new(),
            next: 0,
            contig: String::new(),
            completed: Vec::new(),
        })
    }
    pub(crate) fn add(
        &mut self,
        site: &SVCallRecord,
        record: Call,
        truth: bool,
        contigLength: i32,
        out: &mut Vec<VC>,
    ) -> HtsResult<()> {
        if self.contig != site.contigA {
            self.flush(true, out)?;
            self.contig = site.contigA.to_owned();
        }
        let record = Rc::new(record);
        let id = self.next;
        self.next += 1;
        if truth {
            for eng in &mut self.engines {
                eng.add(&record, id, true, contigLength)?
            }
        } else {
            let mut hits = Vec::new();
            if let Some(strata) = &self.strata {
                strata.getMatches(site, &self.limits, &mut hits)?;
            }
            let mut groups = Vec::with_capacity(hits.len() + 1);
            for name in hits {
                groups.push(self.groups[name]);
            }
            groups.push(self.engines.len() - 1);
            for &i in &groups {
                self.engines[i].add(&record, id, false, contigLength)?
            }
            self.items.insert(
                id,
                ItemTracker {
                    record,
                    remaining: groups.len(),
                    groups,
                    best: None,
                },
            );
        }
        self.flush(false, out)
    }
    pub(crate) fn flush(&mut self, force: bool, out: &mut Vec<VC>) -> HtsResult<()> {
        for i in 0..self.engines.len() {
            self.engines[i].flush(force, &mut self.completed);
            for item in self.completed.drain(..) {
                drop(item.item);
                let entry = self
                    .items
                    .get_mut(&item.id)
                    .ok_or_else(|| state(format!("Unregistered variant id: {}", item.id)))?;
                if let Some(hit) = item.closest {
                    let priority = entry
                        .groups
                        .iter()
                        .position(|&g| g == i)
                        .ok_or("Unregistered group")?;
                    if entry.best.as_ref().is_none_or(|(prev, _)| priority < *prev) {
                        entry.best = Some((priority, hit));
                    }
                }
                entry.remaining -= 1;
                if entry.remaining == 0 {
                    let item = self.items.remove(&item.id).ok_or("Unregistered variant")?;
                    let mut names: Vec<_> = item
                        .groups
                        .iter()
                        .map(|&g| self.engines[g].name.clone())
                        .collect();
                    names.sort_by(|a, b| a.encode_utf16().cmp(b.encode_utf16()));
                    let nearest = item.best.as_ref().map(|(_, (c, res))| (c.as_ref(), *res));
                    // Every matching group has now released the evaluation call.
                    // Move its INFO map to the final context instead of cloning it.
                    let v = Rc::try_unwrap(item.record)
                        .map_err(|_| state("Unreleased evaluation call"))?;
                    out.push(self.annotator.annotate(v, nearest, names)?);
                }
            }
        }
        if force && !self.items.is_empty() {
            return Err(crate::sv_stratification_engine::gatk(
                "Concordance engine is not empty, but it should be",
            ));
        }
        Ok(())
    }
}
