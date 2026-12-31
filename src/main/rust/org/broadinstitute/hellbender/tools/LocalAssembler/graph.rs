//! Oriented directed graph operations. Reverse vertex IDs use the bitwise complement.
#![allow(non_snake_case)]
use super::{createBufferedWriter, BufferedWriter, Failure, GATKPath};
use std::{
    collections::{BTreeMap, HashMap, HashSet},
    io,
};
#[path = "walk.rs"]
mod walk;
pub use walk::*;
pub const KSIZE: usize = 31;
const OVERLAP: usize = KSIZE - 1;
pub type Graph = BTreeMap<i32, Contig>;
pub type Traversal = Vec<i32>;
#[derive(Debug, Clone)]
pub struct Contig {
    pub sequence: String,
    pub max_observations: i32,
    pub first_observations: i32,
    pub last_observations: i32,
    pub predecessors: Vec<i32>,
    pub successors: Vec<i32>,
}
fn invalid(s: &str) -> io::Error {
    io::Error::new(io::ErrorKind::InvalidData, s.to_owned())
}
fn canonical(x: i32) -> i32 {
    if x < 0 {
        !x
    } else {
        x
    }
}
fn node(g: &Graph, x: i32) -> io::Result<&Contig> {
    g.get(&canonical(x))
        .ok_or_else(|| invalid("Unknown vertex"))
}
fn label(x: i32) -> String {
    format!("c{}{}", canonical(x), if x < 0 { "RC" } else { "" })
}
fn as_ref(x: i32) -> String {
    format!("c{}{}", canonical(x), if x < 0 { "-" } else { "+" })
}
fn orientedLabel(v: &Contig, id: i32) -> io::Result<std::borrow::Cow<'_, str>> {
    use std::borrow::Cow;
    if v.sequence.len() < KSIZE || !v.sequence.is_ascii() {
        return Err(invalid("Invalid label"));
    }
    if id >= 0 {
        return Ok(Cow::Borrowed(&v.sequence));
    }
    Ok(Cow::Owned(
        v.sequence
            .bytes()
            .rev()
            .map(|b| crate::base_utils::getComplement(b).unwrap_or(b'N') as char)
            .collect(),
    ))
}
impl Contig {
    pub fn neighbors(&self, id: i32, forward: bool) -> impl DoubleEndedIterator<Item = i32> + '_ {
        let a = if forward == (id >= 0) {
            &self.successors
        } else {
            &self.predecessors
        };
        (0..a.len()).map(move |i| if id < 0 { !a[a.len() - 1 - i] } else { a[i] })
    }
}
fn validateOrder(g: &Graph, order: &[i32]) -> io::Result<()> {
    if order.len() != g.len()
        || order.iter().copied().collect::<HashSet<_>>().len() != order.len()
        || order.iter().any(|x| *x <= 0 || !g.contains_key(x))
    {
        return Err(invalid("Invalid vertex order"));
    }
    Ok(())
}
/// Visit each orientation independently and share cycle membership by canonical ID.
pub fn markCycles(g: &Graph) -> io::Result<HashSet<i32>> {
    mark_cycles_with(g, |_| {})
}
pub(super) fn mark_cycles_with(
    g: &Graph,
    mut visit_id: impl FnMut(i32),
) -> io::Result<HashSet<i32>> {
    struct Frame {
        id: i32,
        low: usize,
        adj: std::vec::IntoIter<i32>,
    }
    let frame = |id: i32, low: usize| -> io::Result<Frame> {
        let adj = node(g, id)?
            .neighbors(id, true)
            .collect::<Vec<_>>()
            .into_iter();
        Ok(Frame { id, low, adj })
    };
    let mut seen = HashMap::new();
    let mut active = Vec::new();
    let mut cycles = HashSet::new();
    for &root in g.keys() {
        if seen.contains_key(&root) {
            continue;
        }
        let visit = seen.len();
        seen.insert(root, visit);
        visit_id(root);
        active.push(root);
        let mut stack = vec![frame(root, visit)?];
        while let Some(top) = stack.last_mut() {
            if let Some(y) = top.adj.next() {
                if let Some(&v) = seen.get(&y) {
                    top.low = top.low.min(v);
                } else {
                    let v = seen.len();
                    seen.insert(y, v);
                    visit_id(y);
                    active.push(y);
                    stack.push(frame(y, v)?);
                }
                continue;
            }
            let done = stack.pop().unwrap();
            if seen[&done.id] == done.low {
                let cyclic = active.last() != Some(&done.id)
                    || node(g, done.id)?
                        .neighbors(done.id, true)
                        .any(|y| y == done.id);
                loop {
                    let x = active
                        .pop()
                        .ok_or_else(|| invalid("Invalid component stack"))?;
                    seen.insert(x, usize::MAX);
                    if cyclic {
                        cycles.insert(canonical(x));
                    }
                    if x == done.id {
                        break;
                    }
                }
            }
            if let Some(parent) = stack.last_mut() {
                parent.low = parent.low.min(done.low)
            }
        }
    }
    Ok(cycles)
}

fn output(
    path: &GATKPath<'_>,
    kind: &str,
    write: impl FnOnce(&mut BufferedWriter) -> io::Result<()>,
) -> Result<(), Failure> {
    let mut w = createBufferedWriter(path)?;
    let result = write(&mut w);
    result.and(w.close()).map_err(|_| {
        Failure(
            2,
            format!("Failed to write {kind}-file {}", path.getRawInputString()),
        )
    })
}
pub fn writeGFA(path: &GATKPath<'_>, g: &Graph, paths: &[Traversal]) -> Result<(), Failure> {
    enum Step {
        Visit(i32),
        Edge(i32, i32),
    }

    validateOutput(g, paths)
        .and_then(|_| validateLinks(g))
        .map_err(|e| Failure::from(e.to_string()))?;
    output(path, "gfa", |w| {
        w.write_str("H\tVN:Z:2.0\n")?;
        let mut done = HashSet::new();
        let mut todo = Vec::new();
        for &root in g.keys() {
            todo.push(Step::Visit(root));
            while let Some(step) = todo.pop() {
                match step {
                    Step::Visit(x) => {
                        if !done.insert(canonical(x)) {
                            continue;
                        }
                        let v = node(g, x)?;
                        if v.sequence.len() < KSIZE || !v.sequence.is_ascii() {
                            return Err(invalid("Invalid label"));
                        }
                        w.write_str(&format!(
                            "S\t{}\t{}\t",
                            label(canonical(x)),
                            v.sequence.len()
                        ))?;
                        w.write_str(&v.sequence)?;
                        w.write_str(&format!(
                            "\tMO:i:{}\tFO:i:{}\tLO:i:{}\n",
                            v.max_observations, v.first_observations, v.last_observations
                        ))?;
                        for y in v.neighbors(x, false).rev() {
                            todo.push(Step::Visit(y));
                        }
                        for y in v.neighbors(x, true).rev() {
                            todo.push(Step::Edge(x, y));
                            todo.push(Step::Visit(y));
                        }
                    }
                    Step::Edge(x, y) => {
                        let n = node(g, x)?.sequence.len();
                        w.write_str(&format!(
                            "E\t*\t{}\t{}\t{}\t{n}$\t0\t{OVERLAP}\t{OVERLAP}M\n",
                            as_ref(x),
                            as_ref(y),
                            n - OVERLAP
                        ))?;
                    }
                }
            }
        }
        for p in paths {
            if p.is_empty() {
                return Err(invalid("Empty traversal"));
            }
            w.write_str("O\t*\t")?;
            for (i, &x) in p.iter().enumerate() {
                node(g, x)?;
                if i > 0 {
                    w.write_str(" ")?
                }
                w.write_str(&as_ref(x))?;
            }
            w.write_str("\n")?;
        }
        Ok(())
    })
}
pub fn writeTraversals(
    path: &GATKPath<'_>,
    name: Option<&str>,
    g: &Graph,
    paths: &[Traversal],
) -> Result<(), Failure> {
    validateOutput(g, paths).map_err(|e| Failure::from(e.to_string()))?;
    output(path, "fasta", |w| {
        for (n, p) in paths.iter().enumerate() {
            if p.is_empty() {
                return Err(invalid("Empty traversal"));
            }
            w.write_str(">")?;
            if let Some(prefix) = name {
                w.write_str(prefix)?;
                w.write_str("_")?
            }
            w.write_str(&format!("t{} ", n + 1))?;
            for (i, &x) in p.iter().enumerate() {
                if i > 0 {
                    w.write_str("+")?
                }
                w.write_str(&label(x))?;
            }
            w.write_str("\n")?;
            for (i, &x) in p.iter().enumerate() {
                let seq = orientedLabel(node(g, x)?, x)?;
                let start = if i == 0 { 0 } else { OVERLAP };
                w.write_str(&seq[start..])?;
            }
            w.write_str("\n")?;
        }
        Ok(())
    })
}
#[derive(Debug, Clone, Copy)]
pub struct WalkOptions {
    pub too_many_traversals: i32,
    pub too_many_scaffolds: i32,
    pub min_sv_size: i32,
    pub no_scaffolding: bool,
}
impl Default for WalkOptions {
    fn default() -> Self {
        Self {
            too_many_traversals: 100_000,
            too_many_scaffolds: 50_000,
            min_sv_size: 50,
            no_scaffolding: false,
        }
    }
}
#[derive(Debug, Clone, Copy, PartialEq, Eq)]
pub enum WalkOutput {
    ContigFallback,
    Traversals,
    ScaffoldFallback,
    Scaffolds,
}
pub fn writeAssembly(
    g: &Graph,
    order: &[i32],
    paths: &[PathIds],
    hash: &dyn Fn(i32) -> i32,
    gfa: &GATKPath<'_>,
    fasta: &GATKPath<'_>,
    name: Option<&str>,
    opts: WalkOptions,
) -> Result<WalkOutput, Failure> {
    let cycles = markCycles(g).map_err(|e| Failure::from(e.to_string()))?;
    write_with_cycles(
        g,
        order,
        paths,
        hash,
        gfa,
        fasta,
        name,
        opts,
        cycles,
        &|_| {},
    )
}
#[allow(clippy::too_many_arguments)]
pub(super) fn write_with_cycles(
    g: &Graph,
    order: &[i32],
    paths: &[PathIds],
    hash: &dyn Fn(i32) -> i32,
    gfa: &GATKPath<'_>,
    fasta: &GATKPath<'_>,
    name: Option<&str>,
    opts: WalkOptions,
    cycles: HashSet<i32>,
    on_walk: &dyn Fn(WalkEvent),
) -> Result<WalkOutput, Failure> {
    let err = |e| Failure::from(format!("LocalAssembler traversal failed: {e:?}"));
    let mut all = match walk::traverse_with_cycles(
        g,
        order,
        paths,
        &cycles,
        opts.too_many_traversals,
        hash,
        on_walk,
    ) {
        Ok(p) => p,
        Err(WalkError::TooManyTraversals) => {
            let single: Vec<Traversal> = order.iter().map(|&x| vec![x]).collect();
            writeTraversals(fasta, name, g, &single)?;
            return Ok(WalkOutput::ContigFallback);
        }
        Err(e) => return Err(err(e)),
    };
    writeGFA(gfa, g, &all)?;
    let result = if opts.no_scaffolding {
        WalkOutput::Traversals
    } else {
        match createScaffolds(
            g,
            &mut all,
            &cycles,
            opts.too_many_scaffolds,
            opts.min_sv_size,
        ) {
            Ok(p) => {
                all = p;
                WalkOutput::Scaffolds
            }
            Err(WalkError::TooManyScaffolds) => WalkOutput::ScaffoldFallback,
            Err(e) => return Err(err(e)),
        }
    };
    writeTraversals(fasta, name, g, &all)?;
    Ok(result)
}

fn findCuts(
    g: &Graph,
    order: &[i32],
    marks: &mut HashSet<i32>,
    visit_id: &mut impl FnMut(i32),
) -> io::Result<()> {
    struct Frame {
        id: i32,
        low: usize,
        children: usize,
        adj: std::vec::IntoIter<i32>,
    }
    let frame = |id: i32, low: usize| -> io::Result<Frame> {
        let v = node(g, id)?;
        let adj = v
            .neighbors(id, true)
            .chain(v.neighbors(id, false))
            .collect::<Vec<_>>()
            .into_iter();
        Ok(Frame {
            id,
            low,
            children: 0,
            adj,
        })
    };
    let mut seen = HashMap::<i32, usize>::new();
    for &root in order {
        if seen.contains_key(&root) {
            continue;
        }
        let visit = seen.len();
        seen.insert(root, visit);
        visit_id(root);
        let mut stack = vec![frame(root, visit)?];
        while !stack.is_empty() {
            let i = stack.len() - 1;
            if let Some(y) = stack[i].adj.next() {
                if i > 0 && y == stack[i - 1].id {
                    continue;
                }
                if let Some(&v) = seen.get(&y) {
                    stack[i].low = stack[i].low.min(v);
                } else {
                    let v = seen.len();
                    seen.insert(y, v);
                    visit_id(y);
                    stack[i].children += 1;
                    stack.push(frame(y, v)?);
                }
            } else {
                let child = stack.pop().unwrap();
                let nonroot = stack.len() > 1;
                if let Some(parent) = stack.last_mut() {
                    parent.low = parent.low.min(child.low);
                    if nonroot && child.low >= seen[&parent.id] {
                        marks.insert(canonical(parent.id));
                    }
                } else if child.children >= 2 {
                    marks.insert(root);
                }
            }
        }
    }
    Ok(())
}
fn unlinkContig(g: &mut Graph, id: i32) -> io::Result<Contig> {
    let removed = g.remove(&id).ok_or_else(|| invalid("Unknown vertex"))?;
    for (outgoing, peers) in [(false, &removed.predecessors), (true, &removed.successors)] {
        for &y in peers {
            if canonical(y) == id {
                continue;
            }
            let peer = g
                .get_mut(&canonical(y))
                .ok_or_else(|| invalid("Unknown neighbor"))?;
            let list = if outgoing == (y >= 0) {
                &mut peer.predecessors
            } else {
                &mut peer.successors
            };
            let i = if y < 0 {
                list.iter().rposition(|&v| v == !id)
            } else {
                list.iter().position(|&v| v == id)
            };
            list.remove(i.ok_or_else(|| invalid("Missing reciprocal link"))?);
        }
    }
    Ok(removed)
}
fn validateLinks(g: &Graph) -> io::Result<()> {
    let mut counts = HashMap::<(i32, bool, i32), usize>::new();
    for (&x, v) in g {
        if x <= 0 {
            return Err(invalid("Expected positive canonical ID"));
        }
        for (forward, list) in [(false, &v.predecessors), (true, &v.successors)] {
            for &y in list {
                *counts.entry((x, forward, y)).or_default() += 1;
            }
        }
    }
    for (&(x, forward, y), count) in &counts {
        let key = (canonical(y), forward == (y < 0), if y < 0 { !x } else { x });
        if counts.get(&key) != Some(count) {
            return Err(invalid("Inconsistent neighbor links"));
        }
    }
    Ok(())
}
pub fn removeThinContigs(
    g: &mut Graph,
    order: &mut Vec<i32>,
    min: i32,
) -> io::Result<Vec<(i32, Contig)>> {
    remove_thin_with(g, order, min, |_| {})
}
pub(super) fn remove_thin_with(
    g: &mut Graph,
    order: &mut Vec<i32>,
    min: i32,
    mut visit_id: impl FnMut(i32),
) -> io::Result<Vec<(i32, Contig)>> {
    validateOrder(g, order)?;
    validateLinks(g)?;
    order.sort_by_key(|x| g[x].max_observations);
    let mut marks = HashSet::new();
    let mut removed = Vec::new();
    loop {
        findCuts(g, order, &mut marks, &mut visit_id)?;
        let Some(i) = order
            .iter()
            .position(|x| g[x].max_observations < min && !marks.contains(x))
        else {
            break;
        };
        let id = order.remove(i);
        removed.push((id, unlinkContig(g, id)?));
    }
    order.sort_unstable();
    Ok(removed)
}
fn contract(g: &mut Graph, id: i32, a: i32, b: i32) -> io::Result<()> {
    let left = node(g, a)?;
    let right = node(g, b)?;
    let l = orientedLabel(left, a)?;
    let r = orientedLabel(right, b)?;
    if l[l.len() - OVERLAP..] != r[..OVERLAP] {
        return Err(invalid("Labels do not overlap"));
    }
    let mut sequence = l.into_owned();
    sequence.push_str(&r[OVERLAP..]);
    let redirect = |x: i32| {
        if x == a || x == b {
            id
        } else if x == !a || x == !b {
            !id
        } else {
            x
        }
    };
    let merged = Contig {
        sequence,
        max_observations: left.max_observations.max(right.max_observations),
        first_observations: if a < 0 {
            left.last_observations
        } else {
            left.first_observations
        },
        last_observations: if b < 0 {
            right.first_observations
        } else {
            right.last_observations
        },
        predecessors: left.neighbors(a, false).map(redirect).collect(),
        successors: right.neighbors(b, true).map(redirect).collect(),
    };
    let peers: HashSet<_> = merged
        .predecessors
        .iter()
        .chain(&merged.successors)
        .map(|&x| canonical(x))
        .filter(|&x| x != id)
        .collect();
    for key in peers {
        let v = g.get_mut(&key).ok_or_else(|| invalid("Unknown neighbor"))?;
        for val in v.predecessors.iter_mut().chain(&mut v.successors) {
            *val = redirect(*val)
        }
    }
    g.remove(&canonical(a));
    g.remove(&canonical(b));
    g.insert(id, merged);
    Ok(())
}
pub fn weldPipes(g: &mut Graph, order: &mut Vec<i32>) -> io::Result<Vec<(i32, i32, i32)>> {
    validateOrder(g, order)?;
    validateLinks(g)?;
    let mut i = 0;
    let mut merged = Vec::new();
    while i < order.len() {
        let x = order[i];
        let here = node(g, x)?;
        let mut pair = None;
        for (forward, links) in [(true, &here.successors), (false, &here.predecessors)] {
            let &[y] = links.as_slice() else { continue };
            if canonical(y) == x {
                continue;
            }
            if node(g, y)?.neighbors(y, !forward).take(2).count() == 1 {
                pair = Some(if forward { (x, y) } else { (y, x) });
                break;
            }
        }
        let Some((a, b)) = pair else {
            i += 1;
            continue;
        };
        let other = if x == a { canonical(b) } else { canonical(a) };
        let j = order
            .iter()
            .position(|&v| v == other)
            .ok_or_else(|| invalid("Missing partner"))?;
        contract(g, x, a, b)?;
        order.remove(j);
        merged.push((x, a, b));
    }
    Ok(merged)
}
fn validateOutput(g: &Graph, paths: &[Traversal]) -> io::Result<()> {
    for (&x, v) in g {
        if x <= 0 || v.sequence.len() < KSIZE || !v.sequence.is_ascii() {
            return Err(invalid("Invalid vertex or label"));
        }
    }
    for p in paths {
        if p.is_empty() {
            return Err(invalid("Empty traversal"));
        }
        for &x in p {
            node(g, x)?;
        }
    }
    Ok(())
}
