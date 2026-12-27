//! Linear-chain compression for sequence vertices.
#![allow(non_snake_case)]
use crate::{
    base_graph::BaseGraph, kmer::invalid, failure::HtsResult, seq_vertex::SeqVertex,
};
use crate::base_vertex::GraphContext;
pub type SeqGraph = BaseGraph<SeqVertex>;

impl SeqGraph {
    pub fn zipLinearChains(&mut self, env: &mut GraphContext) -> HtsResult<bool> {
        // Snapshot starts before changing degrees. Each merge is visible to
        // the next trace, but dense Rust indices stay stable until the end.
        let starts: Vec<_> = (0..self.vertices.len())
            .filter(|&v| self.isLinearChainStart(v))
            .collect();
        if starts.is_empty() {
            return Ok(false);
        }
        let mut live = vec![true; self.vertices.len()];
        let mut merged = false;
        for start in starts {
            let chain = self.traceLinearChain(start);
            merged |= self
                .mergeLinearChainVertex(env, &chain, &mut live)?
                .is_some();
        }
        if merged {
            let discarded: Vec<_> = self
                .edges
                .iter()
                .map(|e| !live[e.source] || !live[e.target])
                .collect();
            self.compact(&live, &discarded);
        }
        Ok(merged)
    }
    fn isLinearChainStart(&self, source: usize) -> bool {
        let incoming = self.incomingEdgesOf(source);
        self.outgoingEdgesOf(source).len() == 1
            && (incoming.len() != 1
                || self.outgoingEdgesOf(self.getEdgeSource(incoming[0])).len() > 1)
    }
    fn traceLinearChain(&self, start: usize) -> Vec<usize> {
        let mut chain = vec![start];
        let mut last = start;
        let reference = self.isReferenceNode(start);
        while let &[edge] = self.outgoingEdgesOf(last) {
            let target = self.getEdgeTarget(edge);
            if self.incomingEdgesOf(target).len() != 1
                || last == target
                || reference != self.isReferenceNode(target)
            {
                break;
            }
            chain.push(target);
            last = target;
        }
        chain
    }
    fn mergeLinearChainVertex(
        &mut self,
        env: &mut GraphContext,
        chain: &[usize],
        live: &mut Vec<bool>,
    ) -> HtsResult<Option<usize>> {
        let Some(&first) = chain.first() else {
            return Err(invalid(
                "BUG: cannot have linear chain with 0 elements but got []",
            ));
        };
        let last = chain[chain.len() - 1];
        if first == last {
            return Ok(None);
        }
        let vertex = self.mergeLinearChainVertices(env, chain)?;
        let added = self.addVertex(env, vertex)?;
        live.push(true);
        // The two loops must remain separate. A back-edge to the first
        // vertex can add a new incoming edge while processing the last.
        for i in 0..self.outgoingEdgesOf(last).len() {
            let id = self.outgoingEdgesOf(last)[i];
            self.addEdge(
                env,
                added,
                self.getEdgeTarget(id),
                self.edges[id].weight.copy()?,
            )?;
        }
        for i in 0..self.incomingEdgesOf(first).len() {
            let id = self.incomingEdgesOf(first)[i];
            self.addEdge(
                env,
                self.getEdgeSource(id),
                added,
                self.edges[id].weight.copy()?,
            )?;
        }
        self.removeLinearChain(env, chain, live)?;
        Ok(Some(added))
    }
    fn mergeLinearChainVertices(&self, env: &mut GraphContext, chain: &[usize]) -> HtsResult<SeqVertex> {
        let mut bases = Vec::with_capacity(
            chain
                .iter()
                .map(|&v| self.vertices[v].getSequence().len())
                .sum(),
        );
        for &v in chain {
            bases.extend_from_slice(self.vertices[v].getSequence());
        }
        SeqVertex::newIn(env, &self.objects, bases.into())
    }
}

use crate::{
    merge_common_suffices::MergeCommonSuffices, merge_diamonds::MergeDiamonds,
    merge_tails::MergeTails, failure::Failure, split_common_suffices::SplitCommonSuffices,
    vertex_based_transformer::VertexBasedTransformer,
};
const MAX_REASONABLE_SIMPLIFICATION_CYCLES: i32 = 100;
impl SeqGraph {
    pub fn simplifyGraph(&mut self, env: &mut GraphContext) -> HtsResult<()> {
        self.simplifyGraphWithLimit(env, i32::MAX)
    }
    pub fn simplifyGraphWithLimit(&mut self, env: &mut GraphContext, maxCycles: i32) -> HtsResult<()> {
        self.zipLinearChains(env)?;
        let mut prev = None;
        for i in 0..maxCycles {
            if i > MAX_REASONABLE_SIMPLIFICATION_CYCLES {
                eprintln!("WARN  SeqGraph - Infinite loop detected in simpliciation routines.  Writing current graph to debugMeMark.dot");
                self.printGraphForCycle()?;
                return Err(Failure(3,format!("java.lang.IllegalStateException: Infinite loop detected in simplification routines for kmer graph {}",self.getKmerSize())));
            }
            if !self.simplifyGraphOnce(env)? {
                break;
            }
            if i > 5 {
                if prev.as_ref().is_some_and(|old| self.graphEquals(old)) {
                    break;
                }
                prev = Some(self.snapshot());
            }
        }
        Ok(())
    }
    fn simplifyGraphOnce(&mut self, env: &mut GraphContext) -> HtsResult<bool> {
        let mut changed = MergeDiamonds.transformUntilComplete(env, self)?;
        changed |= MergeTails.transformUntilComplete(env, self)?;
        changed |= SplitCommonSuffices::default().transformUntilComplete(env, self)?;
        changed |= MergeCommonSuffices.transformUntilComplete(env, self)?;
        changed |= self.zipLinearChains(env)?;
        Ok(changed)
    }
    fn printGraphForCycle(&self) -> HtsResult<()> {
        use std::io::Write;
        let mut out =
            std::io::BufWriter::new(std::fs::File::create("debugMeMark.dot").map_err(|e| {
                Failure(2, format!("Could not read input file debugMeMark.dot: {e}"))
            })?);
        let _ = writeln!(out, "digraph assemblyGraphs {{");
        for e in &self.edges {
            let text = format!(
                "\t{} -> {} ",
                self.vertices[e.source], self.vertices[e.target]
            );
            let _ = write!(out, "{text}[label=\"{}\"];", e.weight.getDotLabel());
            if e.weight.isRef() {
                let _ = writeln!(out, "{text} [color=red];");
            }
        }
        for v in &self.vertices {
            let _ = writeln!(
                out,
                "\t{v} [label=\"{} ({}) {}\",shape=box]",
                v.getSequenceString(),
                v.hashCode(),
                v.getAdditionalInfo()
            );
        }
        let _ = writeln!(out, "}}");
        Ok(())
    }
}
