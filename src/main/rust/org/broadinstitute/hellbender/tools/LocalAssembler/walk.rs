//! Ordered traversal and reduction of a graph with oriented vertices.
#![allow(non_snake_case)]
use super::{canonical, validateOrder, Graph, Traversal, KSIZE, OVERLAP};
use rupicard_jdk::java::{
    lang::object::{JavaEq, JavaHash},
    util::{hash_map::ComparableHashMap, hash_map::HashMap as BucketMap},
};
use std::collections::{HashMap, HashSet};
#[derive(Debug, PartialEq, Eq)]
pub enum WalkError {
    TooManyTraversals,
    TooManyScaffolds,
    InvalidGraph,
    UnsupportedOrdering,
}
fn rc(p: &[i32]) -> Traversal {
    p.iter().rev().map(|&x| !x).collect()
}
fn last(p: &[i32]) -> i32 {
    p[p.len() - 1]
}
fn middle(p: &[i32]) -> &[i32] {
    if p.len() < 3 {
        &[]
    } else {
        &p[1..p.len() - 1]
    }
}
fn valid(g: &Graph, x: i32) -> bool {
    g.get(&canonical(x))
        .is_some_and(|c| c.sequence.len() >= KSIZE && c.sequence.is_ascii())
}
fn isTriviallyDifferent(g: &Graph, a: &[i32], b: &[i32], min: i32) -> bool {
    if a[0] != b[0] || last(a) != last(b) {
        return false;
    }
    let size = |x: i32| g[&canonical(x)].sequence.len() as i32;
    let interior = |p: &[i32]| {
        p.iter()
            .fold(OVERLAP as i32, |n, &x| {
                n.wrapping_add(size(x) - OVERLAP as i32)
            })
            .wrapping_sub(size(p[0]))
            .wrapping_sub(size(last(p)))
    };
    let x = interior(a);
    let y = interior(b);
    if x.wrapping_sub(y).wrapping_abs() >= min {
        return false;
    }
    let max = x.max(y);
    if max < min {
        return true;
    }
    let mut row = vec![0i32; middle(a).len() + 1];
    for (j, &v) in middle(b).iter().enumerate() {
        let mut diagonal = 0i32;
        for (i, &u) in middle(a).iter().enumerate() {
            let old = row[i + 1];
            row[i + 1] = if u == v {
                let ov = if a[i] == b[j] { OVERLAP as i32 } else { 0 };
                diagonal.wrapping_add(size(u) - ov)
            } else {
                row[i].max(old)
            };
            diagonal = old;
        }
    }
    max.wrapping_sub(row[row.len() - 1]) < min
}
pub fn removeTriviallyDifferentTraversals(
    g: &Graph,
    paths: &mut Vec<Traversal>,
    min: i32,
) -> Result<(), WalkError> {
    if paths
        .iter()
        .any(|p| p.is_empty() || p.iter().any(|&x| !valid(g, x)))
    {
        return Err(WalkError::InvalidGraph);
    }
    let support = |p: &Traversal| {
        p.iter()
            .map(|&x| g[&canonical(x)].max_observations)
            .min()
            .unwrap()
    };
    let n = paths.len();
    for i in 0..n {
        paths.push(rc(&paths[i]))
    }
    paths.sort_by(|a, b| {
        a[0].cmp(&b[0])
            .then_with(|| last(a).cmp(&last(b)))
            .then_with(|| support(b).cmp(&support(a)))
            .then_with(|| middle(a).cmp(middle(b)))
            .then_with(|| a.len().cmp(&b.len()))
    });
    paths.dedup();
    paths.dedup_by(|cur, prev| isTriviallyDifferent(g, prev, cur, min));
    let mut live: HashSet<Traversal> = paths.iter().cloned().collect();
    paths.retain(|p| {
        if live.contains(&rc(p)) {
            live.remove(p);
            false
        } else {
            true
        }
    });
    Ok(())
}
type Starts = HashMap<i32, Vec<(usize, bool)>>;
fn walkTraversals(
    p: Traversal,
    touched: &mut [bool],
    starts: &Starts,
    all: &[Traversal],
    cycles: &HashSet<i32>,
) -> Vec<Traversal> {
    let end = last(&p);
    if cycles.contains(&canonical(end)) {
        return vec![p];
    }
    let Some(index) = starts.get(&end) else {
        return vec![p];
    };
    // The starting vertex remains unchanged, stopping the original recursion after one hop.
    index
        .iter()
        .map(|&(i, reverse)| {
            touched[i] = true;
            let mut ext = p.clone();
            if reverse {
                ext.extend(all[i].iter().rev().skip(1).map(|&x| !x))
            } else {
                ext.extend_from_slice(&all[i][1..])
            }
            ext
        })
        .collect()
}
pub fn createScaffolds(
    g: &Graph,
    all: &mut Vec<Traversal>,
    cycles: &HashSet<i32>,
    limit: i32,
    min_sv: i32,
) -> Result<Vec<Traversal>, WalkError> {
    removeTriviallyDifferentTraversals(g, all, min_sv)?;
    let mut starts = Starts::new();
    for (i, p) in all.iter().enumerate() {
        starts.entry(p[0]).or_default().push((i, false));
        starts.entry(!last(p)).or_default().push((i, true));
    }
    let mut touched = vec![false; all.len()];
    let mut output = Vec::new();
    for (i, p) in all.iter().enumerate() {
        if touched[i] {
            continue;
        }
        touched[i] = true;
        let down = walkTraversals(p.clone(), &mut touched, &starts, all, cycles);
        let up = walkTraversals(rc(p), &mut touched, &starts, all, cycles);
        for right in &down {
            for left in &up {
                if output.len() >= limit.max(0) as usize {
                    return Err(WalkError::TooManyScaffolds);
                }
                let mut joined = rc(left);
                joined.extend_from_slice(&right[p.len()..]);
                output.push(joined);
            }
        }
    }
    Ok(output)
}

pub type PathIds = Vec<Option<i32>>;
type Identity<'a> = &'a dyn Fn(i32) -> i32;
struct Hashed<T>(T, i32);
impl<T> JavaHash for Hashed<T> {
    fn java_hash(&self) -> i32 {
        self.1
    }
}
impl<T: PartialEq> JavaEq for Hashed<T> {
    fn java_equals(&self, x: &Self) -> bool {
        self.0 == x.0
    }
}
#[derive(Clone, Copy)]
pub(crate) enum WalkEvent {
    FirstCycle,
    CompareReverse,
}
struct PathSet<'a> {
    data: ComparableHashMap<i32, Vec<(usize, Traversal)>>,
    count: usize,
    limit: i32,
    hash: Identity<'a>,
    on_walk: &'a dyn Fn(WalkEvent),
}
impl<'a> PathSet<'a> {
    fn new(limit: i32, hash: Identity<'a>, on_walk: &'a dyn Fn(WalkEvent)) -> Self {
        Self {
            data: ComparableHashMap::new(),
            count: 0,
            limit,
            hash,
            on_walk,
        }
    }
    fn code(&self, p: &[i32]) -> i32 {
        p.iter().fold(1i32, |h, &x| {
            h.wrapping_mul(31).wrapping_add((self.hash)(x))
        })
    }
    fn add(&mut self, p: Traversal) -> Result<(), WalkError> {
        let rev = rc(&p);
        // An empty HashSet has no allocated table. Java skips hashing the
        // reverse path in that case, which preserves first-use order.
        if self.count != 0
            && self.data.get(&self.code(&rev)).is_some_and(|bin| {
                bin.iter().any(|(_, v)| {
                    if v.len() != rev.len() {
                        return false;
                    }
                    // AbstractList.equals obtains an iterator over the stored
                    // forward list when the hash and path lengths match.
                    (self.on_walk)(WalkEvent::CompareReverse);
                    v == &rev
                })
            })
        {
            return Ok(());
        }
        if self.count >= self.limit.max(0) as usize {
            return Err(WalkError::TooManyTraversals);
        }
        let h = self.code(&p);
        if let Some(bin) = self.data.getMut(&h) {
            if bin.iter().any(|(_, v)| v == &p) {
                return Ok(());
            }
            bin.push((self.count, p));
        } else {
            self.data.put(h, vec![(self.count, p)]);
        }
        self.count += 1;
        Ok(())
    }
    fn paths(&self) -> Result<Vec<Traversal>, WalkError> {
        if self.data.size() == self.count {
            return Ok(self.data.values().map(|v| v[0].1.clone()).collect());
        }
        // Replay distinct list keys in insertion order when their hashes collide.
        let mut entries: Vec<_> = self.data.values().flatten().collect();
        entries.sort_unstable_by_key(|v| v.0);
        let mut keys = BucketMap::new();
        for (_, p) in entries {
            keys.put(Hashed(p.as_slice(), self.code(p)), ())
                .map_err(|_| WalkError::UnsupportedOrdering)?;
        }
        let ordered = keys
            .keySet()
            .map_err(|_| WalkError::UnsupportedOrdering)?
            .map(|v| v.0.to_vec())
            .collect();
        Ok(ordered)
    }
}
#[derive(Clone, Copy)]
struct Transit {
    prev: i32,
    next: i32,
    slot: usize,
}
struct Transits {
    by_node: HashMap<i32, Vec<Transit>>,
    counts: Vec<i32>,
    order: Vec<i32>,
}
fn collectTransitPairCounts(
    n: usize,
    paths: &[PathIds],
    hash: Identity<'_>,
) -> Result<Transits, WalkError> {
    let cap = i32::try_from(n.saturating_mul(3)).map_err(|_| WalkError::InvalidGraph)?;
    let mut keys =
        BucketMap::<Hashed<i32>, ()>::withCapacity(cap).map_err(|_| WalkError::InvalidGraph)?;
    let mut by_node = HashMap::<i32, Vec<Transit>>::new();
    let mut counts = Vec::<i32>::new();
    for p in paths {
        for w in p.windows(3) {
            let (Some(a), Some(b), Some(c)) = (w[0], w[1], w[2]) else {
                continue;
            };
            if let Some(t) = by_node
                .get(&b)
                .and_then(|ts| ts.iter().find(|t| t.prev == a && t.next == c))
            {
                counts[t.slot] = counts[t.slot].wrapping_add(1);
                continue;
            }
            let slot = counts.len();
            counts.push(1);
            for (x, prev, next) in [(b, a, c), (!b, !c, !a)] {
                if !by_node.contains_key(&x) {
                    let _ = keys
                        .computeIfAbsent(Hashed(x, hash(x)), |_| Some(()))
                        .map_err(|_| WalkError::UnsupportedOrdering)?;
                }
                by_node
                    .entry(x)
                    .or_default()
                    .push(Transit { prev, next, slot });
            }
        }
    }
    let order = keys
        .keySet()
        .map_err(|_| WalkError::UnsupportedOrdering)?
        .map(|k| k.0)
        .collect();
    Ok(Transits {
        by_node,
        counts,
        order,
    })
}
impl Transits {
    fn clear(&mut self, p: &[i32]) {
        for w in p.windows(3) {
            if let Some(t) = self
                .by_node
                .get(&w[1])
                .and_then(|ts| ts.iter().find(|t| t.prev == w[0] && t.next == w[2]))
            {
                self.counts[t.slot] = 0;
            }
        }
    }
}
fn addSubPathToLongestPaths(out: &mut Vec<Traversal>, p: Traversal) {
    for old in out.iter_mut() {
        if old.starts_with(&p) {
            return;
        }
        if p.starts_with(old) {
            *old = p;
            return;
        }
    }
    out.push(p);
}
fn findLongestPaths(g: &Graph, paths: &[PathIds], a: i32, b: i32) -> Vec<Traversal> {
    let mut out = Vec::new();
    for p in paths {
        let n = p.len();
        for rev in [false, true] {
            let at = |i: usize| if rev { p[n - 1 - i].map(|x| !x) } else { p[i] };
            let Some(i) = (1..n).find(|&i| at(i - 1) == Some(a) && at(i) == Some(b)) else {
                continue;
            };
            if i + 1 == n {
                continue;
            }
            let mut here = b;
            let mut suffix = Vec::new();
            for j in i + 1..n {
                let Some(next) = at(j) else { break };
                if !g[&canonical(here)].neighbors(here, true).any(|x| x == next) {
                    break;
                }
                suffix.push(next);
                here = next;
            }
            addSubPathToLongestPaths(&mut out, suffix);
        }
    }
    out
}
struct Walk<'a> {
    graph: &'a Graph,
    paths: &'a [PathIds],
    cycles: &'a HashSet<i32>,
    links: Transits,
    extensions: HashMap<(i32, i32), Vec<Traversal>>,
}
impl Walk<'_> {
    fn traverse(
        &mut self,
        prefix: Traversal,
        next: i32,
        out: &mut PathSet<'_>,
    ) -> Result<(), WalkError> {
        enum Job {
            Visit(Traversal, i32, usize),
            Emit(Traversal),
        }
        let mut todo = vec![Job::Visit(prefix, next, 0)];
        let cyclic = |x: i32| self.cycles.contains(&canonical(x));
        while let Some(job) = todo.pop() {
            let (mut p, x, depth) = match job {
                Job::Emit(p) => {
                    out.add(p)?;
                    continue;
                }
                Job::Visit(p, x, d) => (p, x, d),
            };
            let prev = last(&p);
            p.push(x);
            if cyclic(x) {
                if self.extensions.is_empty() && !self.paths.is_empty() {
                    (out.on_walk)(WalkEvent::FirstCycle);
                }
                let paths = self
                    .extensions
                    .entry((prev, x))
                    .or_insert_with(|| findLongestPaths(self.graph, self.paths, prev, x));
                if paths.is_empty() {
                    out.add(p)?;
                    continue;
                }
                for suffix in paths.iter().rev() {
                    let mut q = p.clone();
                    if suffix.is_empty() {
                        todo.push(Job::Emit(q));
                        continue;
                    }
                    if cyclic(last(suffix)) {
                        q.extend_from_slice(suffix);
                        self.links.clear(&q);
                        todo.push(Job::Emit(q));
                    } else {
                        let i = suffix
                            .iter()
                            .position(|&y| !cyclic(y))
                            .ok_or(WalkError::InvalidGraph)?;
                        q.extend_from_slice(&suffix[..i]);
                        self.links.clear(&q);
                        todo.push(Job::Visit(q, suffix[i], depth));
                    }
                }
                continue;
            }
            if depth >= self.graph.len().saturating_mul(2) {
                return Err(WalkError::InvalidGraph);
            }
            // Even an unsuccessful lookup in a populated transit map
            // requests the orientation's identity before adding its path.
            if !self.links.by_node.is_empty() {
                (out.hash)(x);
            }
            let mut head = None;
            if let Some(ts) = self.links.by_node.get(&x) {
                for t in ts.iter().rev() {
                    if t.prev != prev || (prev == !x && p.len() > 2 && p[p.len() - 3] == !t.next) {
                        continue;
                    }
                    self.links.counts[t.slot] = 0;
                    if let Some(y) = head.replace(t.next) {
                        todo.push(Job::Visit(p.clone(), y, depth + 1));
                    }
                }
            }
            if let Some(y) = head {
                todo.push(Job::Visit(p, y, depth + 1))
            } else {
                out.add(p)?
            }
        }
        Ok(())
    }
}
/// The identity function must return a stable hash for each oriented ID.
pub fn traverseAllPaths(
    g: &Graph,
    order: &[i32],
    paths: &[PathIds],
    cycles: &HashSet<i32>,
    limit: i32,
    hash: Identity<'_>,
) -> Result<Vec<Traversal>, WalkError> {
    traverse_with_cycles(g, order, paths, cycles, limit, hash, &|_| {})
}
pub(super) fn traverse_with_cycles(
    g: &Graph,
    order: &[i32],
    paths: &[PathIds],
    cycles: &HashSet<i32>,
    limit: i32,
    hash: Identity<'_>,
    on_walk: &dyn Fn(WalkEvent),
) -> Result<Vec<Traversal>, WalkError> {
    let known = |&x: &i32| g.contains_key(&canonical(x));
    validateOrder(g, order).map_err(|_| WalkError::InvalidGraph)?;
    if order.iter().any(|&x| !valid(g, x))
        || !paths.iter().flatten().flatten().all(known)
        || !g
            .values()
            .all(|v| v.successors.iter().chain(&v.predecessors).all(known))
    {
        return Err(WalkError::InvalidGraph);
    }
    let links = collectTransitPairCounts(g.len(), paths, hash)?;
    let mut ctx = Walk {
        graph: g,
        paths,
        cycles,
        links,
        extensions: HashMap::new(),
    };
    let mut out = PathSet::new(limit, hash, on_walk);
    for &x in order {
        if ctx.links.by_node.contains_key(&x) {
            continue;
        }
        let v = &g[&x];
        if v.successors.is_empty() && v.predecessors.is_empty() {
            out.add(vec![x])?
        }
        for &y in &v.successors {
            ctx.traverse(vec![x], y, &mut out)?
        }
        for &y in &v.predecessors {
            ctx.traverse(vec![!x], !y, &mut out)?
        }
    }
    for remaining in [false, true] {
        for k in 0..ctx.links.order.len() {
            let x = ctx.links.order[k];
            if !remaining && cycles.contains(&canonical(x)) {
                continue;
            }
            for j in 0..ctx.links.by_node[&x].len() {
                let t = ctx.links.by_node[&x][j];
                if ctx.links.counts[t.slot] <= 0 {
                    continue;
                }
                ctx.links.counts[t.slot] = 0;
                if remaining {
                    ctx.traverse(vec![t.prev, x], t.next, &mut out)?;
                    ctx.traverse(vec![!t.next, !x], !t.prev, &mut out)?;
                } else {
                    let mut fwd = PathSet::new(limit, hash, on_walk);
                    ctx.traverse(vec![x], t.next, &mut fwd)?;
                    let mut rev = PathSet::new(limit, hash, on_walk);
                    ctx.traverse(vec![!x], !t.prev, &mut rev)?;
                    let right = fwd.paths()?;
                    for r in rev.paths()? {
                        let left = rc(&r);
                        for f in &right {
                            if last(&left) != f[0] {
                                return Err(WalkError::InvalidGraph);
                            }
                            let mut combined = left.clone();
                            combined.extend_from_slice(&f[1..]);
                            out.add(combined)?;
                        }
                    }
                }
            }
        }
    }
    out.paths()
}
