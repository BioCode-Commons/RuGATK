//! Directed assembly graph. JGraphT decides which edges
//! are accepted. Adjacency lists retain that insertion order for Rust traversals.
#![allow(non_snake_case)]
use crate::{
    base_edge::BaseEdge,
    base_vertex::GraphObjects,
    instance_method::invoke,
    kmer::invalid,
    multi_de_bruijn_vertex::MultiDeBruijnVertex as Vertex,
    multi_sample_edge::MultiSampleEdge,
    reference_types::{Failure, HtsResult},
    seq_vertex::SeqVertex,
};
use jni::{
    objects::{GlobalRef, JMethodID, JObject},
    signature::{Primitive, ReturnType},
    sys::jvalue,
    JNIEnv,
};

pub trait VertexKey {
    fn graphKey(&self) -> &JObject<'static>;
}
impl VertexKey for Vertex {
    fn graphKey(&self) -> &JObject<'static> {
        self.key()
    }
}
impl VertexKey for SeqVertex {
    fn graphKey(&self) -> &JObject<'static> {
        self.key()
    }
}
type Id = usize;
pub struct Edge {
    pub source: Id,
    pub target: Id,
    pub weight: MultiSampleEdge,
}
pub struct BaseGraph<V> {
    kmerSize: i32,
    graph: GlobalRef,
    addVertexId: JMethodID,
    addEdgeId: JMethodID,
    pub(crate) objects: GraphObjects,
    pub(crate) vertices: Vec<V>,
    pub(crate) edges: Vec<Edge>,
    incoming: Vec<Vec<Id>>,
    outgoing: Vec<Vec<Id>>,
}
impl<V: VertexKey> BaseGraph<V> {
    pub fn new(env: &mut JNIEnv, kmerSize: i32) -> HtsResult<Self> {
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
    pub fn hasCycles(&self, env: &mut JNIEnv) -> HtsResult<bool> {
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
                .chain(&self.outgoing[v])
                .any(|&i| self.edges[i].weight.isRef())
    }
    pub(crate) fn addVertex(&mut self, env: &mut JNIEnv, vertex: V) -> HtsResult<Id> {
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
        self.incoming.push(vec![]);
        self.outgoing.push(vec![]);
        Ok(id)
    }
    pub(crate) fn addEdge(
        &mut self,
        env: &mut JNIEnv,
        source: Id,
        target: Id,
        weight: MultiSampleEdge,
    ) -> HtsResult<bool> {
        let e = self.objects.token(env)?;
        let e = env.auto_local(e);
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
        env: &mut JNIEnv,
        remove: &[bool],
    ) -> HtsResult<Vec<Option<Id>>> {
        let mut keep = vec![false; self.vertices.len()];
        for (e, &discard) in self.edges.iter().zip(remove) {
            if discard {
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
            } else {
                keep[e.source] = true;
                keep[e.target] = true;
            }
        }
        let mut ids = Vec::with_capacity(keep.len());
        let mut n = 0;
        for (v, &alive) in self.vertices.iter().zip(&keep) {
            if alive {
                ids.push(Some(n));
                n += 1;
            } else {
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
                ids.push(None);
            }
        }
        if n == keep.len() && !remove.iter().any(|&x| x) {
            return Ok(ids);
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
        Ok(ids)
    }
    pub fn toSequenceGraph(&self, env: &mut JNIEnv) -> HtsResult<BaseGraph<SeqVertex>> {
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
    pub(crate) fn removeEdge(&mut self, env: &mut JNIEnv, index: Id) -> HtsResult<Edge> {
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
            group.retain_mut(|i| {
                if *i == index {
                    return false;
                }
                if *i > index {
                    *i -= 1;
                }
                true
            });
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
    pub fn removePathsNotConnectedToRef(&mut self, env: &mut JNIEnv) -> HtsResult<()> {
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
