//! Streaming single-linkage and maximal-clique clustering. Shared items are
//! released after their last active cluster is processed.
#![allow(non_snake_case)]
use crate::{
    canonical_sv_collapser::CanonicalSVCollapser, canonical_sv_linkage, cnv_linkage::CNVLinkage,
    failure::HtsResult, reference_context_native::ReferenceContext,
    sv_call_record::ActiveCall as Call,
    sv_cluster_arguments::SVClusterEngineArgumentsCollection as Args,
    sv_stratification_engine::gatk,
};
use std::{
    collections::{HashMap, HashSet},
    rc::Rc,
};

#[derive(Copy, Clone, PartialEq, Eq)]
pub(crate) enum ClusteringType {
    SingleLinkage,
    MaxClique,
}
pub(crate) enum Linkage {
    Canonical(Args, bool),
    Defragment(CNVLinkage),
}
impl Linkage {
    fn areClusterable(&self, a: &Call, b: &Call, length: i32) -> HtsResult<bool> {
        match self {
            Self::Canonical(p, enable) => {
                Ok(canonical_sv_linkage::areClusterableWithMode(a, b, p, *enable)?.is_some())
            }
            Self::Defragment(linkage) => linkage.areClusterable(a, b, length),
        }
    }
    fn getMaxClusterableStartingPosition(&self, v: &Call, length: i32) -> i32 {
        match self {
            Self::Canonical(p, _) => {
                canonical_sv_linkage::getMaxClusterableStartingPosition(v, p, length)
            }
            Self::Defragment(linkage) => linkage.getMaxClusterableStartingPosition(v, length),
        }
    }
}
pub(crate) struct Item {
    id: u32,
    pub(crate) call: Rc<Call>,
    limit: i32,
}
struct Cluster {
    id: u32,
    maxClusterableStart: i32,
    items: Vec<Rc<Item>>,
}
impl Cluster {
    fn append(&mut self, item: Rc<Item>) {
        self.maxClusterableStart = self.maxClusterableStart.max(item.limit);
        self.items.push(item);
    }
}
pub(crate) struct SVClusterEngine {
    pub(crate) group: Option<String>,
    linkage: Linkage,
    collapser: CanonicalSVCollapser,
    active: Vec<Cluster>,
    clusteringType: ClusteringType,
    currentContig: String,
    nextItemId: u32,
    nextClusterId: u32,
    lastStart: i32,
    buckets: usize,
}
fn bucket(hash: u32, capacity: usize) -> usize {
    (hash ^ (hash >> 16)) as usize & (capacity - 1)
}
impl SVClusterEngine {
    pub(crate) fn new(
        clusteringType: ClusteringType,
        collapser: CanonicalSVCollapser,
        linkage: Linkage,
    ) -> Self {
        Self {
            clusteringType,
            collapser,
            linkage,
            group: None,
            active: Vec::new(),
            currentContig: String::new(),
            nextItemId: 0,
            nextClusterId: 0,
            lastStart: 0,
            buckets: 16,
        }
    }
    fn registerItem(&mut self, call: Rc<Call>, length: i32) -> HtsResult<Rc<Item>> {
        let start = call.site.getStart();
        if start < self.lastStart {
            return Err(gatk(
                "Items must be added in order of increasing start coordinate",
            ));
        }
        self.lastStart = start;
        let limit = self
            .linkage
            .getMaxClusterableStartingPosition(&call, length);
        let id = self.nextItemId;
        self.nextItemId = self.nextItemId.wrapping_add(1);
        Ok(Rc::new(Item { id, call, limit }))
    }
    fn seedWithExistingCluster(&mut self, item: &Rc<Item>, mut items: Vec<Rc<Item>>) {
        items.push(item.clone());
        let maxClusterableStart = items
            .iter()
            .map(|v| v.limit)
            .max()
            .expect("non-empty cluster");
        let id = self.nextClusterId;
        self.nextClusterId = self.nextClusterId.wrapping_add(1);
        self.active.push(Cluster {
            id,
            items,
            maxClusterableStart,
        });
        if self.active.len() > self.buckets * 3 / 4 {
            self.buckets *= 2;
        }
    }
    fn seedCluster(&mut self, item: &Rc<Item>) {
        self.seedWithExistingCluster(item, Vec::new())
    }
    fn processClusters(
        &self,
        done: Vec<Cluster>,
        reference: &mut ReferenceContext,
    ) -> HtsResult<Vec<Call>> {
        done.into_iter()
            .map(|c| {
                self.collapser
                    .collapse(c.items, reference, self.group.as_deref())
            })
            .collect()
    }
    fn combineClusters(&mut self, ids: &[u32], item: &Rc<Item>) {
        let mut items = Vec::new();
        let mut seen = HashSet::new();
        for c in self.active.extract_if(.., |c| ids.contains(&c.id)) {
            items.extend(c.items.into_iter().filter(|v| seen.insert(v.id)));
        }
        self.seedWithExistingCluster(item, items);
    }
    fn cluster(&mut self, item: &Rc<Item>, length: i32) -> HtsResult<Vec<Cluster>> {
        // Upstream computes the distinct links *before* expiring clusters.
        // Failure order (including absent ECN) depends on this sequence.
        let mut linked = HashMap::new();
        for old in self.active.iter().flat_map(|v| &v.items) {
            if let std::collections::hash_map::Entry::Vacant(entry) = linked.entry(old.id) {
                entry.insert(self.linkage.areClusterable(&item.call, &old.call, length)?);
            }
        }
        let mut augment = Vec::new();
        let mut partial = Vec::new();
        let mut seeded = HashSet::new();
        for c in &self.active {
            if item.call.site.getStart() > c.maxClusterableStart {
                continue;
            }
            if self.clusteringType == ClusteringType::SingleLinkage {
                if c.items.iter().any(|v| linked[&v.id]) {
                    augment.push(c.id);
                }
            } else {
                let matched: Vec<_> = c.items.iter().filter(|v| linked[&v.id]).cloned().collect();
                if matched.len() == c.items.len() {
                    augment.push(c.id);
                } else if !matched.is_empty()
                    && seeded.insert(matched.iter().map(|v| v.id).collect::<Vec<_>>())
                {
                    partial.push(matched);
                }
            }
        }
        let any = !partial.is_empty() || !augment.is_empty();
        if !partial.is_empty() {
            // HashSet<List<Integer>> precedes the augmented item sets;
            // stable sort by size leaves ties in Java encounter order.
            let cap = (partial.len() * 4 / 3 + 1).max(16).next_power_of_two();
            partial.sort_by_key(|set| {
                bucket(
                    set.iter()
                        .fold(1u32, |h, v| h.wrapping_mul(31).wrapping_add(v.id)),
                    cap,
                )
            });
            partial.extend(
                self.active
                    .iter()
                    .filter(|c| augment.contains(&c.id))
                    .map(|c| c.items.clone()),
            );
            for set in &mut partial {
                let cap = (set.len() * 4 / 3 + 1).max(16).next_power_of_two();
                set.sort_by_key(|v| bucket(v.id, cap));
            }
            partial.sort_by_key(Vec::len);
            for (i, seed) in partial.iter().enumerate() {
                if !partial[i + 1..]
                    .iter()
                    .any(|other| seed.iter().all(|v| other.iter().any(|w| v.id == w.id)))
                {
                    self.seedWithExistingCluster(item, seed.clone());
                }
            }
        }
        if !any {
            self.seedCluster(item);
        } else if self.clusteringType == ClusteringType::SingleLinkage {
            self.combineClusters(&augment, item);
        } else {
            for c in &mut self.active {
                if augment.contains(&c.id) {
                    c.append(item.clone());
                }
            }
        }
        let done = self
            .active
            .extract_if(.., |c| {
                item.call.site.getStart() > c.maxClusterableStart
                    && !c.items.iter().any(|v| v.id == item.id)
            })
            .collect();
        self.active.sort_by_key(|c| bucket(c.id, self.buckets));
        Ok(done)
    }
    pub(crate) fn addAndFlush(
        &mut self,
        call: impl Into<Rc<Call>>,
        length: i32,
        reference: &mut ReferenceContext,
    ) -> HtsResult<Vec<Call>> {
        let call = call.into();
        if self.currentContig != call.site.getContig() {
            let result = self.flush(reference)?;
            self.currentContig = call.site.getContig().to_owned();
            self.lastStart = 0;
            let item = self.registerItem(call, length)?;
            self.seedCluster(&item);
            Ok(result)
        } else {
            let item = self.registerItem(call, length)?;
            let done = self.cluster(&item, length)?;
            self.processClusters(done, reference)
        }
    }
    pub(crate) fn flush(&mut self, reference: &mut ReferenceContext) -> HtsResult<Vec<Call>> {
        let done = std::mem::take(&mut self.active);
        let result = self.processClusters(done, reference)?;
        self.nextItemId = 0;
        self.nextClusterId = 0;
        Ok(result)
    }
}
