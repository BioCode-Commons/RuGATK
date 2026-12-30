//! Assembly outcome, paired graphs and their shared set of discovered haplotypes.
#![allow(non_snake_case, non_camel_case_types)]
use std::{
    cell::{Cell, RefCell},
    rc::Rc,
};
use crate::haplotype_native::Haplotype;
pub type SharedHaplotype = Rc<RefCell<Haplotype>>;
pub type SharedHaplotypes = Rc<RefCell<Vec<SharedHaplotype>>>;
use crate::{
    base_graph::BaseGraph,
    kmer::invalid,
    read_threading_graph::ReadThreadingGraph,
    failure::{Failure, HtsResult},
    seq_vertex::SeqVertex,
};

#[derive(Debug, Clone, Copy, PartialEq, Eq)]
pub enum Status {
    FAILED,
    JUST_ASSEMBLED_REFERENCE,
    ASSEMBLED_SOME_VARIATION,
}

pub struct AssemblyResult {
    status: Status,
    graph: Option<BaseGraph<SeqVertex>>,
    threadingGraph: Option<ReadThreadingGraph>,
    discoveredHaplotypes: RefCell<Option<SharedHaplotypes>>,
    containsSuspectHaplotypes: Cell<bool>,
}
impl AssemblyResult {
    pub(crate) fn intoThreadingGraph(self) -> Option<ReadThreadingGraph> {
        self.threadingGraph
    }
    pub fn new(
        status: Status,
        graph: Option<BaseGraph<SeqVertex>>,
        threadingGraph: Option<ReadThreadingGraph>,
    ) -> HtsResult<Self> {
        if status != Status::FAILED && graph.is_none() && threadingGraph.is_none() {
            return Err(invalid(format!("graph is null but status is {status:?}")));
        }
        Ok(Self {
            status,
            graph,
            threadingGraph,
            discoveredHaplotypes: RefCell::new(None),
            containsSuspectHaplotypes: Cell::new(false),
        })
    }
    pub fn getDiscoveredHaplotypes(&self) -> Option<SharedHaplotypes> {
        self.discoveredHaplotypes.borrow().clone()
    }
    pub fn setDiscoveredHaplotypes(&self, haps: Option<SharedHaplotypes>) {
        *self.discoveredHaplotypes.borrow_mut() = haps;
    }
    pub fn containsSuspectHaplotypes(&self) -> bool {
        self.containsSuspectHaplotypes.get()
    }
    pub fn setContainsSuspectHaplotypes(&self, suspect: bool) {
        self.containsSuspectHaplotypes.set(suspect);
    }
    pub fn getStatus(&self) -> Status {
        self.status
    }
    pub fn getSeqGraph(&self) -> Option<&BaseGraph<SeqVertex>> {
        self.graph.as_ref()
    }
    pub fn getSeqGraphMut(&mut self) -> Option<&mut BaseGraph<SeqVertex>> {
        self.graph.as_mut()
    }
    pub fn getThreadingGraph(&self) -> Option<&ReadThreadingGraph> {
        self.threadingGraph.as_ref()
    }
    pub fn getKmerSize(&self) -> HtsResult<i32> {
        if let Some(graph) = self.getSeqGraph() {
            return Ok(graph.getKmerSize());
        }
        self.getThreadingGraph().map(|g|g.getKmerSize()).ok_or_else(||Failure(3,"java.lang.NullPointerException: Cannot invoke \"org.broadinstitute.hellbender.tools.walkers.haplotypecaller.readthreading.AbstractReadThreadingGraph.getKmerSize()\" because \"this.threadingGraph\" is null".into()))
    }
}
