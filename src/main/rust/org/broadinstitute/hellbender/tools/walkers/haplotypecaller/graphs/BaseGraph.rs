//! Directed assembly graph with insertion-ordered adjacency lists.
//! The JNI build delegates edge admission and cycle detection to JGraphT.
#![allow(non_snake_case)]
use crate::{
    base_edge::BaseEdge,
    base_vertex::{GraphContext, GraphObjects},
    failure::{Failure, HtsResult},
    multi_de_bruijn_vertex::MultiDeBruijnVertex as Vertex,
    multi_sample_edge::MultiSampleEdge,
    seq_vertex::SeqVertex,
};
#[cfg(feature = "htsjdk-jni")]
use crate::{instance_method::invoke, kmer::invalid};
#[cfg(feature = "htsjdk-jni")]
use jni::{
    objects::{GlobalRef, JMethodID, JObject},
    signature::{Primitive, ReturnType},
    sys::jvalue,
};

pub trait VertexKey {
    #[cfg(not(feature = "htsjdk-jni"))]
    fn graphKey(&self) -> u64;
    #[cfg(feature = "htsjdk-jni")]
    fn graphKey(&self) -> &JObject<'static>;
}
impl VertexKey for Vertex {
    #[cfg(not(feature = "htsjdk-jni"))]
    fn graphKey(&self) -> u64 {
        self.key()
    }
    #[cfg(feature = "htsjdk-jni")]
    fn graphKey(&self) -> &JObject<'static> {
        self.key()
    }
}
impl VertexKey for SeqVertex {
    #[cfg(not(feature = "htsjdk-jni"))]
    fn graphKey(&self) -> u64 {
        self.key()
    }
    #[cfg(feature = "htsjdk-jni")]
    fn graphKey(&self) -> &JObject<'static> {
        self.key()
    }
}
type Id = usize;
// Most k-mer vertices have just one edge in each direction. Keep
// that index inline; branch points retain insertion order in a vector.
#[derive(Clone)]
enum IncidentEdges {
    Empty,
    Single(Id),
    Branch(Vec<Id>),
}
impl std::ops::Deref for IncidentEdges {
    type Target = [Id];
    fn deref(&self) -> &[Id] {
        match self {
            Self::Empty => &[],
            Self::Single(id) => std::slice::from_ref(id),
            Self::Branch(ids) => ids,
        }
    }
}
impl IncidentEdges {
    fn push(&mut self, id: Id) {
        match self {
            Self::Empty => *self = Self::Single(id),
            Self::Single(first) => *self = Self::Branch(vec![*first, id]),
            Self::Branch(ids) => ids.push(id),
        }
    }
    fn clear(&mut self) {
        match self {
            Self::Branch(ids) => ids.clear(),
            _ => *self = Self::Empty,
        }
    }
    fn remove_and_reindex(&mut self, removed: Id) {
        let keep = |id: &mut Id| {
            if *id == removed {
                return false;
            }
            if *id > removed {
                *id -= 1;
            }
            true
        };
        match self {
            Self::Empty => (),
            Self::Single(id) => {
                if !keep(id) {
                    *self = Self::Empty;
                }
            }
            Self::Branch(ids) => ids.retain_mut(keep),
        }
    }
}
#[derive(Clone)]
pub struct Edge {
    pub source: Id,
    pub target: Id,
    pub weight: MultiSampleEdge,
}
pub struct BaseGraph<V> {
    kmerSize: i32,
    #[cfg(not(feature = "htsjdk-jni"))]
    keys: std::collections::HashSet<u64>,
    #[cfg(feature = "htsjdk-jni")]
    graph: GlobalRef,
    #[cfg(feature = "htsjdk-jni")]
    addVertexId: JMethodID,
    #[cfg(feature = "htsjdk-jni")]
    addEdgeId: JMethodID,
    pub(crate) objects: GraphObjects,
    pub(crate) vertices: Vec<V>,
    pub(crate) edges: Vec<Edge>,
    incoming: Vec<IncidentEdges>,
    outgoing: Vec<IncidentEdges>,
}
impl<V: VertexKey> BaseGraph<V> {
    #[cfg(feature = "htsjdk-jni")]
    pub fn new(env: &mut GraphContext, kmerSize: i32) -> HtsResult<Self> {
        if kmerSize <= 0 {
            return Err(invalid(format!("kmerSize must be > 0 but got {kmerSize}")));
        }
        let graph = env.with_local_frame(8, |env| -> HtsResult<GlobalRef> {
            let edge = env.find_class("java/lang/Object")?;
            let g = env.new_object(
                "org/jgrapht/graph/DefaultDirectedGraph",
                "(Ljava/lang/Class;)V",
                &[(&edge).into()],
            )?;
            Ok(env.new_global_ref(g)?)
        })?;
        let cls = env.get_object_class(graph.as_obj())?;
        let cls = env.auto_local(cls);
        let addVertexId = env.get_method_id(&*cls, "addVertex", "(Ljava/lang/Object;)Z")?;
        let addEdgeId = env.get_method_id(
            &*cls,
            "addEdge",
            "(Ljava/lang/Object;Ljava/lang/Object;Ljava/lang/Object;)Z",
        )?;
        Ok(Self {
            kmerSize,
            graph,
            addVertexId,
            addEdgeId,
            objects: GraphObjects::new(env)?,
            vertices: vec![],
            edges: vec![],
            incoming: vec![],
            outgoing: vec![],
        })
    }
    #[cfg(feature = "htsjdk-jni")]
    pub fn hasCycles(&self, env: &mut GraphContext) -> HtsResult<bool> {
        let d = env.new_object(
            "org/jgrapht/alg/CycleDetector",
            "(Lorg/jgrapht/Graph;)V",
            &[self.graph.as_obj().into()],
        )?;
        let d = env.auto_local(d);
        Ok(invoke!(env, &*d, "detectCycles", "()Z", &[])?.z()?)
    }
    fn hasReferenceEdge(&self, edges: &[Id]) -> bool {
        edges.iter().any(|&e| self.edges[e].weight.isRef())
    }
    pub fn isRefSource(&self, v: Id) -> bool {
        !self.hasReferenceEdge(&self.incoming[v])
            && (self.hasReferenceEdge(&self.outgoing[v]) || self.vertices.len() == 1)
    }
    pub fn isRefSink(&self, v: Id) -> bool {
        !self.hasReferenceEdge(&self.outgoing[v])
            && (self.hasReferenceEdge(&self.incoming[v]) || self.vertices.len() == 1)
    }
    pub fn getKmerSize(&self) -> i32 {
        self.kmerSize
    }
    pub fn vertexSet(&self) -> &[V] {
        &self.vertices
    }
    pub fn edgeSet(&self) -> &[Edge] {
        &self.edges
    }
    pub fn getEdgeSource(&self, e: Id) -> Id {
        self.edges[e].source
    }
    pub fn getEdgeTarget(&self, e: Id) -> Id {
        self.edges[e].target
    }
    pub fn incomingEdgesOf(&self, v: Id) -> &[Id] {
        &self.incoming[v]
    }
    pub fn outgoingEdgesOf(&self, v: Id) -> &[Id] {
        &self.outgoing[v]
    }
    pub fn isSource(&self, v: Id) -> bool {
        self.incoming[v].is_empty()
    }
    pub fn isSink(&self, v: Id) -> bool {
        self.outgoing[v].is_empty()
    }
    pub fn getSources(&self) -> impl Iterator<Item = Id> + '_ {
        (0..self.vertices.len()).filter(|&v| self.isSource(v))
    }
    pub fn getSinks(&self) -> impl Iterator<Item = Id> + '_ {
        (0..self.vertices.len()).filter(|&v| self.isSink(v))
    }
    pub fn isReferenceNode(&self, v: Id) -> bool {
        self.vertices.len() == 1
            || self.incoming[v]
                .iter()
                .chain(self.outgoing[v].iter())
                .any(|&i| self.edges[i].weight.isRef())
    }
    #[cfg(feature = "htsjdk-jni")]
    pub(crate) fn addVertex(&mut self, env: &mut GraphContext, vertex: V) -> HtsResult<Id> {
        let id = self.vertices.len();
        // SAFETY: the global graph keeps its class live. addVertexId is resolved
        // on that class for a single Object argument and a boolean return.
        let args = [jvalue {
            l: vertex.graphKey().as_raw(),
        }];
        let added = unsafe {
            env.call_method_unchecked(
                self.graph.as_obj(),
                self.addVertexId,
                ReturnType::Primitive(Primitive::Boolean),
                &args,
            )?
        }
        .z()?;
        if !added {
            return Err(Failure(
                3,
                "java.lang.IllegalStateException: Duplicate vertex identity".into(),
            ));
        }
        self.vertices.push(vertex);
        self.incoming.push(IncidentEdges::Empty);
        self.outgoing.push(IncidentEdges::Empty);
        Ok(id)
    }
    #[cfg(feature = "htsjdk-jni")]
    pub(crate) fn addEdge(
        &mut self,
        env: &mut GraphContext,
        source: Id,
        target: Id,
        weight: MultiSampleEdge,
    ) -> HtsResult<bool> {
        let e = self.objects.token(env)?;
        let e = env.auto_local(e);
        self.addEdgeWithKey(env, source, target, weight, &e)
    }
    #[cfg(feature = "htsjdk-jni")]
    pub(crate) fn addEdgeWithKey(
        &mut self,
        env: &mut GraphContext,
        source: Id,
        target: Id,
        weight: MultiSampleEdge,
        e: &JObject,
    ) -> HtsResult<bool> {
        let args = [
            jvalue {
                l: self.vertices[source].graphKey().as_raw(),
            },
            jvalue {
                l: self.vertices[target].graphKey().as_raw(),
            },
            jvalue { l: e.as_raw() },
        ];
        // SAFETY: addEdgeId is resolved on this receiver for three Object
        // arguments and a boolean return. Both keys and the edge remain live.
        let ok = unsafe {
            env.call_method_unchecked(
                self.graph.as_obj(),
                self.addEdgeId,
                ReturnType::Primitive(Primitive::Boolean),
                &args,
            )?
        }
        .z()?;
        if ok {
            let id = self.edges.len();
            self.edges.push(Edge {
                source,
                target,
                weight,
            });
            self.incoming[target].push(id);
            self.outgoing[source].push(id);
        }
        Ok(ok)
    }
    pub fn weights(&self) -> impl Iterator<Item = &BaseEdge> {
        self.edges.iter().map(|e| &*e.weight)
    }
}
impl BaseGraph<Vertex> {
    // AbstractReadThreadingGraph removes every orphan, including a sole vertex.
    // The returned table remaps the caller's k-mer index and reference path.
    pub(crate) fn removeChainsAndOrphans(
        &mut self,
        env: &mut GraphContext,
        remove: &[bool],
    ) -> HtsResult<Vec<Option<Id>>> {
        self.removeEdgesAndOrphans(env, remove, false)
    }
}

impl<V: VertexKey> BaseGraph<V> {
    fn removeEdgesAndOrphans(
        &mut self,
        env: &mut GraphContext,
        remove: &[bool],
        preserveRefSource: bool,
    ) -> HtsResult<Vec<Option<Id>>> {
        let mut keep = vec![false; self.vertices.len()];
        for (e, &discard) in self.edges.iter().zip(remove) {
            if discard {
                #[cfg(feature = "htsjdk-jni")]
                {
                    let old = invoke!(
                        env,
                        self.graph.as_obj(),
                        "removeEdge",
                        "(Ljava/lang/Object;Ljava/lang/Object;)Ljava/lang/Object;",
                        &[
                            self.vertices[e.source].graphKey().into(),
                            self.vertices[e.target].graphKey().into()
                        ]
                    )?
                    .l()?;
                    let old = env.auto_local(old);
                    if old.is_null() {
                        return Err(Failure(3, "Missing edge in JGraphT".into()));
                    }
                }
            } else {
                keep[e.source] = true;
                keep[e.target] = true;
            }
        }
        // A sole vertex is a reference source even without an incident edge.
        if preserveRefSource && keep.len() == 1 {
            keep[0] = true;
        }
        self.retainSubgraph(env, &keep, remove)
    }
    fn retainSubgraph(
        &mut self,
        env: &mut GraphContext,
        keep: &[bool],
        remove: &[bool],
    ) -> HtsResult<Vec<Option<Id>>> {
        #[cfg(not(feature = "htsjdk-jni"))]
        let _ = env;
        #[cfg(feature = "htsjdk-jni")]
        for (v, &alive) in self.vertices.iter().zip(keep) {
            if !alive {
                self.removeVertex(env, v)?;
            }
        }
        Ok(self.compact(keep, remove))
    }
    #[cfg(feature = "htsjdk-jni")]
    fn removeVertex(&self, env: &mut GraphContext, v: &V) -> HtsResult<()> {
        if !invoke!(
            env,
            self.graph.as_obj(),
            "removeVertex",
            "(Ljava/lang/Object;)Z",
            &[v.graphKey().into()]
        )?
        .z()?
        {
            return Err(Failure(3, "Missing vertex in JGraphT".into()));
        }
        Ok(())
    }
    pub(crate) fn compact(&mut self, keep: &[bool], remove: &[bool]) -> Vec<Option<Id>> {
        let mut ids = Vec::with_capacity(keep.len());
        let mut n = 0;
        for &alive in keep {
            ids.push(alive.then_some(n));
            if alive {
                n += 1;
            }
        }
        if n == keep.len() && !remove.iter().any(|&x| x) {
            return ids;
        }
        #[cfg(not(feature = "htsjdk-jni"))]
        for (v, &keep) in self.vertices.iter().zip(keep) {
            if !keep {
                self.keys.remove(&v.graphKey());
            }
        }
        let mut retained = keep.iter();
        self.vertices.retain(|_| *retained.next().unwrap());
        let mut discarded = remove.iter();
        self.edges.retain(|_| !*discarded.next().unwrap());
        self.incoming.truncate(n);
        self.outgoing.truncate(n);
        for group in self.incoming.iter_mut().chain(&mut self.outgoing) {
            group.clear();
        }
        for (i, e) in self.edges.iter_mut().enumerate() {
            e.source = ids[e.source].expect("retained edge source");
            e.target = ids[e.target].expect("retained edge target");
            self.incoming[e.target].push(i);
            self.outgoing[e.source].push(i);
        }
        ids
    }
}

impl BaseGraph<SeqVertex> {
    pub(crate) fn removeAllVertices(
        &mut self,
        env: &mut GraphContext,
        vertices: &[Id],
    ) -> HtsResult<Vec<Option<Id>>> {
        #[cfg(not(feature = "htsjdk-jni"))]
        let _ = env;
        let mut live = vec![true; self.vertices.len()];
        for &v in vertices {
            if live[v] {
                #[cfg(feature = "htsjdk-jni")]
                self.removeVertex(env, &self.vertices[v])?;
                live[v] = false;
            }
        }
        let remove: Vec<_> = self
            .edges
            .iter()
            .map(|e| !live[e.source] || !live[e.target])
            .collect();
        Ok(self.compact(&live, &remove))
    }
    #[cfg(feature = "htsjdk-jni")]
    pub(crate) fn edgeKey(&self, env: &mut GraphContext, edge: Id) -> HtsResult<GlobalRef> {
        let e = &self.edges[edge];
        let token = invoke!(
            env,
            self.graph.as_obj(),
            "getEdge",
            "(Ljava/lang/Object;Ljava/lang/Object;)Ljava/lang/Object;",
            &[
                self.vertices[e.source].graphKey().into(),
                self.vertices[e.target].graphKey().into()
            ]
        )?
        .l()?;
        let token = env.auto_local(token);
        if token.is_null() {
            return Err(Failure(3, "Missing edge in JGraphT".into()));
        }
        Ok(env.new_global_ref(&*token)?)
    }
    pub(crate) fn incomingVerticesOf(&self, v: Id) -> Vec<Id> {
        self.incomingEdgesOf(v)
            .iter()
            .map(|&edge| self.getEdgeSource(edge))
            .collect()
    }
    pub(crate) fn outgoingVerticesOf(&self, v: Id) -> Vec<Id> {
        self.outgoingEdgesOf(v)
            .iter()
            .map(|&edge| self.getEdgeTarget(edge))
            .collect()
    }
    pub(crate) fn addOrUpdateEdge(
        &mut self,
        env: &mut GraphContext,
        source: Id,
        target: Id,
        weight: MultiSampleEdge,
    ) -> HtsResult<()> {
        if let Some(&edge) = self
            .outgoingEdgesOf(source)
            .iter()
            .find(|&&e| self.getEdgeTarget(e) == target)
        {
            self.edges[edge].weight.add(&weight);
        } else {
            self.addEdge(env, source, target, weight)?;
        }
        Ok(())
    }
    // JGraphT removes all incident edges as each vertex is removed. Update
    // the adjacency lists of surviving neighbors now; the edge array and
    // retired vertex slots are compacted once per zip pass.
    pub(crate) fn removeLinearChain(
        &mut self,
        _env: &mut GraphContext,
        chain: &[Id],
        live: &mut [bool],
    ) -> HtsResult<()> {
        for &v in chain {
            #[cfg(feature = "htsjdk-jni")]
            self.removeVertex(_env, &self.vertices[v])?;
            live[v] = false;
        }
        for &v in chain {
            for &id in self.incoming[v].iter() {
                let u = self.edges[id].source;
                if live[u] {
                    let retained: Vec<_> = self.outgoing[u]
                        .iter()
                        .copied()
                        .filter(|&e| live[self.edges[e].target])
                        .collect();
                    self.outgoing[u].clear();
                    for edge in retained {
                        self.outgoing[u].push(edge);
                    }
                }
            }
            for &id in self.outgoing[v].iter() {
                let u = self.edges[id].target;
                if live[u] {
                    let retained: Vec<_> = self.incoming[u]
                        .iter()
                        .copied()
                        .filter(|&e| live[self.edges[e].source])
                        .collect();
                    self.incoming[u].clear();
                    for edge in retained {
                        self.incoming[u].push(edge);
                    }
                }
            }
        }
        Ok(())
    }
    /// Follow only non-reference edges upstream of the reference source
    /// and downstream of the reference sink. Keep indices stable until the
    /// entire removal set is known, including when a flank has a cycle.
    pub fn cleanNonRefPaths(&mut self, env: &mut GraphContext) -> HtsResult<()> {
        let (Some(source), Some(sink)) = (
            self.getReferenceSourceVertex(),
            self.getReferenceSinkVertex(),
        ) else {
            return Ok(());
        };
        if self.isSource(source) && self.isSink(sink) {
            return self.removeSingletonOrphanVertices(env);
        }
        let mut remove = vec![false; self.edges.len()];
        for (start, forward) in [(source, false), (sink, true)] {
            let mut pending = vec![start];
            while let Some(v) = pending.pop() {
                let indices = if forward {
                    self.outgoingEdgesOf(v)
                } else {
                    self.incomingEdgesOf(v)
                };
                for &id in indices {
                    if !remove[id] && !self.edges[id].weight.isRef() {
                        remove[id] = true;
                        pending.push(if forward {
                            self.getEdgeTarget(id)
                        } else {
                            self.getEdgeSource(id)
                        });
                    }
                }
            }
        }
        self.removeEdgesAndOrphans(env, &remove, true)?;
        Ok(())
    }
    fn isSingletonOrphan(&self, v: Id) -> bool {
        self.isSource(v) && self.isSink(v) && !self.isRefSource(v)
    }
    pub fn removeSingletonOrphanVertices(&mut self, env: &mut GraphContext) -> HtsResult<()> {
        if !(0..self.vertices.len()).any(|v| self.isSingletonOrphan(v)) {
            return Ok(());
        }
        let keep: Vec<_> = (0..self.vertices.len())
            .map(|v| !self.isSingletonOrphan(v))
            .collect();
        self.retainSubgraph(env, &keep, &vec![false; self.edges.len()])?;
        Ok(())
    }
    pub fn removeVerticesNotConnectedToRefRegardlessOfEdgeDirection(
        &mut self,
        env: &mut GraphContext,
    ) -> HtsResult<()> {
        let mut keep = vec![false; self.vertices.len()];
        if let Some(start) = self.getReferenceSourceVertex() {
            let mut pending = vec![start];
            keep[start] = true;
            while let Some(v) = pending.pop() {
                for u in self
                    .incomingEdgesOf(v)
                    .iter()
                    .map(|&i| self.getEdgeSource(i))
                    .chain(
                        self.outgoingEdgesOf(v)
                            .iter()
                            .map(|&i| self.getEdgeTarget(i)),
                    )
                {
                    if !keep[u] {
                        keep[u] = true;
                        pending.push(u);
                    }
                }
            }
        }
        if keep.iter().all(|&b| b) {
            return Ok(());
        }
        // JGraphT removeVertex also removes its incident edges.
        let remove: Vec<_> = self
            .edges
            .iter()
            .map(|e| !keep[e.source] || !keep[e.target])
            .collect();
        self.retainSubgraph(env, &keep, &remove)?;
        Ok(())
    }
}

impl BaseGraph<Vertex> {
    pub fn toSequenceGraph(&self, env: &mut GraphContext) -> HtsResult<BaseGraph<SeqVertex>> {
        let mut graph = BaseGraph::new(env, self.kmerSize)?;
        graph.vertices.reserve_exact(self.vertices.len());
        graph.incoming.reserve_exact(self.vertices.len());
        graph.outgoing.reserve_exact(self.vertices.len());
        graph.edges.reserve_exact(self.edges.len());

        // Mirror MultiDeBruijnVertex.sufficesAsByteArray. Only the immutable
        // sequence is shared. Each occurrence still gets a fresh JVM identity.
        let mut suffixes: [Option<std::rc::Rc<[u8]>>; 256] = [const { None }; 256];
        for (i, v) in self.vertices.iter().enumerate() {
            let source = self.isSource(i);
            let bases = v.getAdditionalSequence(source)?;
            let sequence = if source {
                bases.into()
            } else {
                suffixes[bases[0] as usize]
                    .get_or_insert_with(|| bases.into())
                    .clone()
            };
            let mut seq = SeqVertex::newIn(env, &graph.objects, sequence)?;
            seq.setAdditionalInfo(v.getAdditionalInfo().to_owned());
            graph.addVertex(env, seq)?;
        }
        for e in &self.edges {
            graph.addEdge(env, e.source, e.target, e.weight.copy()?)?;
        }
        Ok(graph)
    }
}

impl<V: VertexKey> BaseGraph<V> {
    pub fn getNextReferenceVertex(
        &self,
        v: Id,
        allowNonRefPaths: bool,
        blacklistedEdge: Option<Id>,
    ) -> Option<Id> {
        let outgoing = self.outgoingEdgesOf(v);
        if let Some(&edge) = outgoing.iter().find(|&&e| self.edges[e].weight.isRef()) {
            return Some(self.getEdgeTarget(edge));
        }
        if !allowNonRefPaths {
            return None;
        }
        let mut candidates = outgoing
            .iter()
            .copied()
            .filter(|&e| Some(e) != blacklistedEdge);
        let e = candidates.next()?;
        candidates.next().is_none().then(|| self.getEdgeTarget(e))
    }

    pub fn getPrevReferenceVertex(&self, v: Id) -> Option<Id> {
        self.incomingEdgesOf(v)
            .iter()
            .map(|&e| self.getEdgeSource(e))
            .find(|&u| self.isReferenceNode(u))
    }

    /// Head extension replaces an edge but leaves the old source in the graph.
    /// Preserve vertex identities and the insertion order of the remaining edges.
    #[cfg(feature = "htsjdk-jni")]
    pub(crate) fn removeEdge(&mut self, env: &mut GraphContext, index: Id) -> HtsResult<Edge> {
        let e = &self.edges[index];
        let old = invoke!(
            env,
            self.graph.as_obj(),
            "removeEdge",
            "(Ljava/lang/Object;Ljava/lang/Object;)Ljava/lang/Object;",
            &[
                self.vertices[e.source].graphKey().into(),
                self.vertices[e.target].graphKey().into()
            ]
        )?
        .l()?;
        let old = env.auto_local(old);
        if old.is_null() {
            return Err(Failure(3, "Missing edge in JGraphT".into()));
        }
        for group in self.incoming.iter_mut().chain(&mut self.outgoing) {
            group.remove_and_reindex(index);
        }
        Ok(self.edges.remove(index))
    }
}

impl<V: VertexKey> BaseGraph<V> {
    pub fn getReferenceSourceVertex(&self) -> Option<Id> {
        (0..self.vertices.len()).find(|&v| self.isRefSource(v))
    }
    pub fn getReferenceSinkVertex(&self) -> Option<Id> {
        (0..self.vertices.len()).find(|&v| self.isRefSink(v))
    }
    // Only the set of visited vertices from BaseGraphIterator is used here.
    fn reachable(&self, start: Id, forward: bool) -> Vec<bool> {
        let mut seen = vec![false; self.vertices.len()];
        let mut queue = std::collections::VecDeque::from([start]);
        seen[start] = true;
        while let Some(v) = queue.pop_front() {
            let edges = if forward {
                self.outgoingEdgesOf(v)
            } else {
                self.incomingEdgesOf(v)
            };
            for &e in edges {
                let next = if forward {
                    self.getEdgeTarget(e)
                } else {
                    self.getEdgeSource(e)
                };
                if !seen[next] {
                    seen[next] = true;
                    queue.push_back(next);
                }
            }
        }
        seen
    }
}
impl crate::read_threading_graph::ReadThreadingGraph {
    pub fn removePathsNotConnectedToRef(&mut self, env: &mut GraphContext) -> HtsResult<()> {
        let (Some(source), Some(sink)) = (
            self.getReferenceSourceVertex(),
            self.getReferenceSinkVertex(),
        ) else {
            return Err(Failure(
                3,
                "java.lang.IllegalStateException: Graph must have ref source and sink vertices"
                    .into(),
            ));
        };
        // The sole vertex is both endpoints, even without a reference edge.
        if self.vertices.len() > 1 {
            let fromSource = self.reachable(source, true);
            let toSink = self.reachable(sink, false);
            // An edge lies on a source-to-sink path precisely when both tests pass.
            let remove: Vec<_> = self
                .edges
                .iter()
                .map(|e| !fromSource[e.source] || !toSink[e.target])
                .collect();
            self.removeChainsAndOrphans(env, &remove)?;
        }
        self.checkUniqueEnd(self.getSinks(), "sink")?;
        self.checkUniqueEnd(self.getSources(), "source")
    }
    fn checkUniqueEnd(&self, mut nodes: impl Iterator<Item = Id>, kind: &str) -> HtsResult<()> {
        if let (Some(a), Some(b)) = (nodes.next(), nodes.next()) {
            let values = [a, b]
                .into_iter()
                .chain(nodes)
                .map(|v| self.vertices[v].to_string())
                .collect::<Vec<_>>()
                .join(", ");
            return Err(Failure(3,format!("java.lang.IllegalStateException: Should have eliminated all but the reference {kind}, but found [{values}]")));
        }
        Ok(())
    }
}

// BaseGraph.graphEquals ignores identities, weights and additional labels.
// Preserve edge direction and the asymmetric vertex membership predicate.
pub(crate) struct GraphSnapshot {
    sequences: Vec<Vec<u8>>,
    endpoints: Vec<(usize, usize)>,
}
impl BaseGraph<SeqVertex> {
    pub(crate) fn snapshot(&self) -> GraphSnapshot {
        GraphSnapshot {
            sequences: self
                .vertices
                .iter()
                .map(|v| v.getSequence().to_vec())
                .collect(),
            endpoints: self.edges.iter().map(|e| (e.source, e.target)).collect(),
        }
    }
    pub(crate) fn graphEquals(&self, other: &GraphSnapshot) -> bool {
        if self.vertices.len() != other.sequences.len() || self.edges.len() != other.endpoints.len()
        {
            return false;
        }
        let same = |e: &Edge, &(a, b): &(usize, usize)| {
            self.vertices[e.source].getSequence() == other.sequences[a]
                && self.vertices[e.target].getSequence() == other.sequences[b]
        };
        other
            .sequences
            .iter()
            .all(|s| self.vertices.iter().any(|v| v.getSequence() == s))
            && other
                .endpoints
                .iter()
                .all(|p| self.edges.iter().any(|e| same(e, p)))
            && self
                .edges
                .iter()
                .all(|e| other.endpoints.iter().any(|p| same(e, p)))
    }
    pub fn removePathsNotConnectedToRef(&mut self, env: &mut GraphContext) -> HtsResult<()> {
        let (Some(source), Some(sink)) = (
            self.getReferenceSourceVertex(),
            self.getReferenceSinkVertex(),
        ) else {
            return Err(Failure(
                3,
                "java.lang.IllegalStateException: Graph must have ref source and sink vertices"
                    .into(),
            ));
        };
        let forward = self.reachable(source, true);
        let backward = self.reachable(sink, false);
        let remove: Vec<_> = (0..self.vertices.len())
            .filter(|&i| !forward[i] || !backward[i])
            .collect();
        if !remove.is_empty() {
            self.removeAllVertices(env, &remove)?;
        }
        for (kind, nodes) in [
            ("sink", self.getSinks().collect::<Vec<_>>()),
            ("source", self.getSources().collect::<Vec<_>>()),
        ] {
            if nodes.len() > 1 {
                let values = nodes
                    .into_iter()
                    .map(|v| self.vertices[v].to_string())
                    .collect::<Vec<_>>()
                    .join(", ");
                return Err(Failure(3,format!("java.lang.IllegalStateException: Should have eliminated all but the reference {kind}, but found [{values}]")));
            }
        }
        Ok(())
    }
}

impl BaseGraph<SeqVertex> {
    // AbstractBaseGraph.clone copies the containers but shares vertex and
    // edge keys. Remove cycle edges before discarding unreachable vertices.
    #[cfg(feature = "htsjdk-jni")]
    pub(crate) fn cloneForSearch(
        &self,
        env: &mut GraphContext,
        discard: &[bool],
        remove: &[bool],
    ) -> HtsResult<(Self, Vec<Option<usize>>)> {
        let graph = invoke!(
            env,
            self.graph.as_obj(),
            "clone",
            "()Ljava/lang/Object;",
            &[]
        )?
        .l()?;
        let graph = env.auto_local(graph);
        let mut result = Self {
            kmerSize: self.kmerSize,
            graph: env.new_global_ref(&*graph)?,
            addVertexId: self.addVertexId,
            addEdgeId: self.addEdgeId,
            objects: GraphObjects::new(env)?,
            vertices: self.vertices.iter().map(SeqVertex::sharedKey).collect(),
            edges: self.edges.clone(),
            incoming: self.incoming.clone(),
            outgoing: self.outgoing.clone(),
        };
        for (e, &reject) in self.edges.iter().zip(discard) {
            if reject {
                let key = invoke!(
                    env,
                    result.graph.as_obj(),
                    "removeEdge",
                    "(Ljava/lang/Object;Ljava/lang/Object;)Ljava/lang/Object;",
                    &[
                        self.vertices[e.source].graphKey().into(),
                        self.vertices[e.target].graphKey().into()
                    ]
                )?
                .l()?;
                let key = env.auto_local(key);
                if key.is_null() {
                    return Err(Failure(3, "Missing edge in JGraphT".into()));
                }
            }
        }
        let keep: Vec<_> = remove.iter().map(|b| !*b).collect();
        let removed: Vec<_> = self
            .edges
            .iter()
            .zip(discard)
            .map(|(e, &reject)| reject || remove[e.source] || remove[e.target])
            .collect();
        let ids = result.retainSubgraph(env, &keep, &removed)?;
        Ok((result, ids))
    }
}

impl BaseGraph<SeqVertex> {
    /// Bases of the reference path in an unlinked sequence graph. A path
    /// contributing no vertices corresponds to the original null byte array.
    pub fn getReferenceBytes(
        &self,
        fromVertex: Id,
        toVertex: Id,
        includeStart: bool,
        includeStop: bool,
    ) -> Option<Vec<u8>> {
        let mut bases = None;
        let mut append = |v: Id| {
            bases
                .get_or_insert_with(Vec::new)
                .extend_from_slice(self.vertices[v].getAdditionalSequence(self.isSource(v)))
        };
        if includeStart {
            append(fromVertex)
        }
        let mut next = self.getNextReferenceVertex(fromVertex, false, None);
        while let Some(v) = next {
            if v == toVertex {
                if includeStop {
                    append(v)
                }
                break;
            }
            append(v);
            next = self.getNextReferenceVertex(v, false, None);
        }
        bases
    }
}

#[cfg(not(feature = "htsjdk-jni"))]
#[path = "BaseGraph/native.rs"]
mod native;
