//! Ordered bidirected contig graphs used by structural variant discovery.
//! A connection points to an index in the owning assembly. Connections on the
//! opposite strand are reciprocal, so cloning a graph needs no pointer fixups.
#![allow(non_snake_case)]
use crate::{
    base_utils::simpleComplement,
    failure::{Failure, HtsResult},
    sv_kmer::SVKmer,
    sv_kmer_short::SVKmerShort,
    sv_kmerizer::SVKmerizer,
};
use ruhtsjdk::htsjdk::samtools::util::SequenceUtil;
use std::{
    collections::{HashMap, HashSet},
    io::{self, Write},
};

#[derive(Clone, Copy, Debug, Eq, PartialEq)]
pub struct Connection {
    pub target: usize,
    pub overlap: i32,
    pub reverse: bool,
    pub target_reverse: bool,
}
impl Connection {
    pub fn reciprocal(self, source: usize) -> Self {
        Self {
            target: source,
            overlap: self.overlap,
            reverse: !self.target_reverse,
            target_reverse: !self.reverse,
        }
    }
}

#[derive(Clone, Debug, Default, Eq, PartialEq)]
pub struct Contig {
    pub sequence: Vec<u8>,
    pub coverage: Option<Vec<u8>>,
    pub supporting_reads: i32,
    pub connections: Vec<Connection>,
}
impl Contig {
    pub fn new(sequence: Vec<u8>, coverage: Option<Vec<u8>>, supporting_reads: i32) -> Self {
        Self {
            sequence,
            coverage,
            supporting_reads,
            connections: Vec::new(),
        }
    }
    fn singleton(&self, reverse: bool) -> Option<(usize, Connection)> {
        let mut links = self
            .connections
            .iter()
            .copied()
            .enumerate()
            .filter(|(_, c)| c.reverse == reverse);
        let first = links.next()?;
        links.next().is_none().then_some(first)
    }
    fn predecessors(&self) -> usize {
        self.connections.iter().filter(|e| e.reverse).count()
    }
}

#[derive(Clone, Debug, Default, Eq, PartialEq)]
pub struct Assembly {
    pub contigs: Vec<Contig>,
}
pub(crate) fn invalid(msg: impl Into<String>) -> Failure {
    Failure(3, msg.into())
}
impl Assembly {
    pub fn connect(&mut self, source: usize, edge: Connection) -> HtsResult<()> {
        if source >= self.contigs.len() || edge.target >= self.contigs.len() {
            return Err(invalid("Contig index out of range"));
        }
        self.contigs[source].connections.push(edge);
        self.contigs[edge.target]
            .connections
            .push(edge.reciprocal(source));
        Ok(())
    }
    pub(crate) fn validate(&self) -> HtsResult<()> {
        for (id, c) in self.contigs.iter().enumerate() {
            if c.coverage
                .as_ref()
                .is_some_and(|v| v.len() != c.sequence.len())
            {
                return Err(invalid(format!("Invalid coverage for tig{id}")));
            }
            if c.connections.iter().any(|e| e.target >= self.contigs.len()) {
                return Err(invalid(format!("Invalid connection for tig{id}")));
            }
        }
        Ok(())
    }
    pub fn writeGFA(&self, mut out: impl Write) -> io::Result<()> {
        writeln!(out, "H\tVN:Z:1.0")?;
        let strand = |r| if r { '-' } else { '+' };
        for (i, c) in self.contigs.iter().enumerate() {
            write!(out, "S\ttig{i}\t")?;
            out.write_all(&c.sequence)?;
            writeln!(
                out,
                "\tLN:i:{}\tRC:i:{}",
                c.sequence.len(),
                c.supporting_reads
            )?;
            for e in &c.connections {
                if e.target >= self.contigs.len() {
                    return Err(io::Error::new(
                        io::ErrorKind::InvalidInput,
                        "Invalid GFA target",
                    ));
                }
                if i <= e.target {
                    let op = if e.overlap < 0 { 'H' } else { 'M' };
                    writeln!(
                        out,
                        "L\ttig{i}\t{}\ttig{}\t{}\t{}{op}",
                        strand(e.reverse),
                        e.target,
                        strand(e.target_reverse),
                        e.overlap.unsigned_abs()
                    )?;
                }
            }
        }
        Ok(())
    }
    /// Keep the surviving order and translate every edge to the new numbering.
    fn retain(mut self, order: &[usize]) -> HtsResult<Self> {
        let mut map = vec![usize::MAX; self.contigs.len()];
        for (new, &id) in order.iter().enumerate() {
            map[id] = new;
        }
        let mut kept = Vec::with_capacity(order.len());
        for &id in order {
            let mut c = std::mem::take(&mut self.contigs[id]);
            c.connections.retain_mut(|e| {
                e.target = map[e.target];
                e.target != usize::MAX
            });
            kept.push(c);
        }
        Ok(Self { contigs: kept })
    }
}

const K: i32 = 31;
#[derive(Clone, Copy, Eq, PartialEq, Hash)]
struct Location {
    id: usize,
    offset: usize,
    canonical: bool,
}
fn windows(seq: &[u8]) -> impl Iterator<Item = (usize, SVKmerShort, bool)> + '_ {
    SVKmerizer::consecutive(seq, K, SVKmerShort::default())
        .enumerate()
        .map(|(i, k)| {
            let key = k.canonical(K).expect("31 is odd");
            (i, key, k == key)
        })
}

/// Test an entire contained sequence at most once per candidate offset and
/// orientation. Previously discarded contigs cannot shadow a later candidate.
pub fn removeShadowedContigs(graph: Assembly) -> HtsResult<Assembly> {
    graph.validate()?;
    let mut index: HashMap<SVKmerShort, Vec<Location>> = HashMap::new();
    for (id, c) in graph.contigs.iter().enumerate() {
        for (offset, key, canonical) in windows(&c.sequence) {
            index.entry(key).or_default().push(Location {
                id,
                offset,
                canonical,
            });
        }
    }
    let mut deleted = vec![false; graph.contigs.len()];
    let mut tested = HashSet::new();
    for (i, c) in graph.contigs.iter().enumerate() {
        tested.clear();
        let query = &c.sequence;
        let limit = query.len() / 100;
        'search: for (pos, key, canonical) in windows(query) {
            for hit in &index[&key] {
                if hit.id == i || deleted[hit.id] {
                    continue;
                }
                let target = &graph.contigs[hit.id].sequence;
                let rc = canonical != hit.canonical;
                let seed = if rc {
                    target.len() - hit.offset - K as usize
                } else {
                    hit.offset
                };
                let Some(start) = seed.checked_sub(pos) else {
                    continue;
                };
                if query.len() > target.len() - start || !tested.insert((hit.id, start, rc)) {
                    continue;
                }
                let errors = query
                    .iter()
                    .enumerate()
                    .filter(|&(j, b)| {
                        *b != if rc {
                            simpleComplement(target[target.len() - start - j - 1])
                        } else {
                            target[start + j]
                        }
                    })
                    .take(limit + 1)
                    .count();
                if errors <= limit {
                    deleted[i] = true;
                    break 'search;
                }
            }
        }
    }
    let order = (0..deleted.len())
        .filter(|&i| !deleted[i])
        .collect::<Vec<_>>();
    graph.retain(&order)
}

/// Follow orientations on both ends. Joined sequences have no per-base
/// coverage, but an isolated contig retains its original coverage vector.
fn joinContigs(graph: &Assembly, first: usize, path: &[Connection]) -> HtsResult<Contig> {
    let start = &graph.contigs[first];
    if path.is_empty() {
        return Ok(start.clone());
    }
    let mut length = start.sequence.len();
    let mut support = start.supporting_reads;
    for edge in path {
        let next = &graph.contigs[edge.target];
        let overlap =
            usize::try_from(edge.overlap).map_err(|_| invalid("Cannot join across a gap"))?;
        let extra = next
            .sequence
            .len()
            .checked_sub(overlap)
            .ok_or_else(|| invalid("Overlap exceeds target length"))?;
        length = length
            .checked_add(extra)
            .ok_or_else(|| invalid("Contig length overflow"))?;
        support = support.wrapping_add(next.supporting_reads);
    }
    let mut bases = Vec::new();
    bases
        .try_reserve_exact(length)
        .map_err(|err| invalid(err.to_string()))?;
    bases.extend_from_slice(&start.sequence);
    if path[0].reverse {
        SequenceUtil::reverseComplementInPlace(&mut bases);
    }
    for e in path {
        let target = &graph.contigs[e.target].sequence;
        let offset = e.overlap as usize;
        if e.target_reverse {
            let pos = bases.len();
            bases.extend_from_slice(&target[..target.len() - offset]);
            SequenceUtil::reverseComplementInPlace(&mut bases[pos..]);
        } else {
            bases.extend_from_slice(&target[offset..]);
        }
    }
    Ok(Contig::new(bases, None, support))
}

fn replaceConnection(neighbor: &mut Contig, old: Connection, new: Connection) {
    for link in &mut neighbor.connections {
        if link.target == old.target
            && link.reverse == old.reverse
            && link.target_reverse == old.target_reverse
        {
            *link = new;
        }
    }
}

fn joinContigsWithConnections(
    graph: &mut Assembly,
    first: usize,
    edge_id: usize,
    back_id: usize,
) -> HtsResult<usize> {
    let edge = graph.contigs[first].connections[edge_id];
    let last = edge.target;
    let mut joined = joinContigs(graph, first, &[edge])?;
    let id = graph.contigs.len();
    graph.contigs.push(Contig::default());
    // Process the two lists in order. Replacing a link can change the
    // second list when the edge closes a ring. Take each snapshot lazily.
    for (old, omit, reverse) in [(first, edge_id, true), (last, back_id, false)] {
        for (k, link) in graph.contigs[old]
            .connections
            .clone()
            .into_iter()
            .enumerate()
        {
            if k == omit {
                continue;
            }
            let fresh = Connection { reverse, ..link };
            replaceConnection(
                &mut graph.contigs[link.target],
                link.reciprocal(old),
                fresh.reciprocal(id),
            );
            joined.connections.push(fresh);
        }
    }
    // Keep retired vertices referenced by circular paths. A linear chain
    // needs only the current sequence and its two external adjacency lists.
    if first != last
        && !joined
            .connections
            .iter()
            .any(|e| e.target == first || e.target == last)
    {
        graph.contigs[first] = Contig::default();
        graph.contigs[last] = Contig::default();
    }
    graph.contigs[id] = joined;
    Ok(id)
}

/// Vertices exposed to the outer traversal are a subset of all reachable
/// vertices. Circular joins can still refer to an earlier contig identity.
pub struct ContractedAssembly {
    graph: Assembly,
    order: Vec<usize>,
}
impl From<Assembly> for ContractedAssembly {
    fn from(graph: Assembly) -> Self {
        let order = (0..graph.contigs.len()).collect();
        Self { graph, order }
    }
}
impl ContractedAssembly {
    pub fn contigs(&self) -> impl Iterator<Item = &Contig> {
        self.order.iter().map(|&i| &self.graph.contigs[i])
    }
    /// Materialize a standalone adjacency list when all edges refer to members.
    pub fn into_indexed(self) -> HtsResult<Assembly> {
        let mut keep = vec![false; self.graph.contigs.len()];
        for &i in &self.order {
            keep[i] = true;
        }
        if self
            .contigs()
            .any(|c| c.connections.iter().any(|e| !keep[e.target]))
        {
            return Err(invalid(
                "A circular assembly requires expansion before export",
            ));
        }
        self.graph.retain(&self.order)
    }
}
pub fn removeUnbranchedConnections(mut graph: Assembly) -> HtsResult<ContractedAssembly> {
    graph.validate()?;
    let count = graph.contigs.len();
    let mut ordered = Vec::with_capacity(count);
    let mut seen = vec![false; count];
    for i in 0..count {
        if seen[i] {
            continue;
        }
        seen[i] = true;
        let mut current = i;
        for direction in [true, false] {
            while let Some((edge_id, edge)) = graph.contigs[current].singleton(direction) {
                if seen[edge.target] {
                    break;
                }
                let Some((back_id, _)) = graph.contigs[edge.target].singleton(!edge.target_reverse)
                else {
                    break;
                };
                seen[edge.target] = true;
                current = joinContigsWithConnections(&mut graph, current, edge_id, back_id)?;
                seen.push(false);
            }
        }
        ordered.push(current);
    }
    Ok(ContractedAssembly {
        graph,
        order: ordered,
    })
}

// A work stack keeps long paths independent of the process stack size. Each
// active strand is released after all its children have been visited.
#[derive(Clone, Copy)]
enum Frame {
    Follow {
        origin: usize,
        begin: usize,
        edge: Connection,
    },
    Finish {
        origin: usize,
        begin: usize,
        emit: bool,
    },
}
fn tracePaths(
    graph: &Assembly,
    root: usize,
    reverse: bool,
    examined: &mut [bool],
    output: &mut Vec<Contig>,
) -> HtsResult<()> {
    let mut active = HashSet::new();
    let mut path = Vec::new();
    let mut stack = Vec::new();
    let schedule = |stack: &mut Vec<Frame>, node: usize, rev: bool, origin: usize, begin: usize| {
        for &edge in graph.contigs[node].connections.iter().rev() {
            if edge.reverse == rev && edge.overlap >= 0 {
                stack.push(Frame::Follow {
                    origin,
                    begin,
                    edge,
                });
            }
        }
    };
    examined[root] = true;
    active.insert((root, reverse));
    schedule(&mut stack, root, reverse, root, 0);
    while let Some(frame) = stack.pop() {
        match frame {
            Frame::Follow {
                origin,
                begin,
                edge,
            } => {
                path.push(edge);
                let next = edge.target;
                let strand = (next, edge.target_reverse);
                if !active.insert(strand) {
                    // Include the repeated end once, then stop this branch.
                    output.push(joinContigs(graph, origin, &path[begin..])?);
                    path.pop();
                    continue;
                }
                let c = &graph.contigs[next];
                let incoming = c.predecessors();
                let phasing = incoming > 1 && c.connections.len() - incoming > 1;
                let first_visit = !std::mem::replace(&mut examined[next], true);
                let end = stack.len();
                stack.push(Frame::Finish {
                    origin,
                    begin,
                    emit: true,
                });
                if phasing {
                    // A many-to-many junction starts independent paths. Do
                    // not infer which incoming and outgoing branches pair.
                    if first_visit {
                        schedule(&mut stack, next, strand.1, next, path.len());
                    }
                } else {
                    schedule(&mut stack, next, strand.1, origin, begin);
                    if stack.len() > end + 1 {
                        stack[end] = Frame::Finish {
                            origin,
                            begin,
                            emit: false,
                        };
                    }
                }
            }
            Frame::Finish {
                origin,
                begin,
                emit,
            } => {
                if emit {
                    output.push(joinContigs(graph, origin, &path[begin..])?);
                }
                let edge = path.pop().expect("one finish per traversed edge");
                active.remove(&(edge.target, edge.target_reverse));
            }
        }
    }
    Ok(())
}
pub fn expandAssemblyGraph(input: impl Into<ContractedAssembly>) -> HtsResult<Assembly> {
    let ContractedAssembly { graph, order } = input.into();
    graph.validate()?;
    let mut examined = vec![false; graph.contigs.len()];
    let mut output = Vec::with_capacity(order.len());
    for &i in &order {
        if examined[i] {
            continue;
        }
        let c = &graph.contigs[i];
        if c.connections.is_empty() {
            examined[i] = true;
            output.push(c.clone());
            continue;
        }
        let n = c.predecessors();
        if n == 0 || n == c.connections.len() {
            tracePaths(&graph, i, n != 0, &mut examined, &mut output)?;
        }
    }
    for &i in &order {
        if !examined[i] {
            tracePaths(&graph, i, false, &mut examined, &mut output)?;
        }
    }
    Ok(Assembly { contigs: output })
}
pub fn reviseAssembly(
    mut graph: Assembly,
    remove_shadowed: bool,
    expand: bool,
) -> HtsResult<Assembly> {
    graph.validate()?;
    if remove_shadowed {
        graph = removeShadowedContigs(graph)?;
    }
    if expand {
        graph = expandAssemblyGraph(removeUnbranchedConnections(graph)?)?;
    }
    Ok(graph)
}

#[cfg(all(feature = "bwa-index", target_os = "linux", target_arch = "x86_64"))]
pub use crate::fermi_lite_native::createAssembly;
#[cfg(all(feature = "bwa-index", target_os = "linux", target_arch = "x86_64"))]
use crate::{
    aligned_assembly_or_excuse::formatAssemblyID,
    bwa_mem_aligner::{Alignment, BwaMemAligner},
    bwa_mem_index::BwaMemIndex,
    sv_fastq_utils::{writeFastqStream, FastqRead},
};

#[cfg(all(feature = "bwa-index", target_os = "linux", target_arch = "x86_64"))]
pub enum AlignedAssemblyOrExcuse {
    Excuse {
        interval_id: i32,
        message: String,
    },
    Aligned {
        interval_id: i32,
        assembly: Assembly,
        seconds_in_assembly: i32,
        alignments: Vec<Vec<Alignment>>,
    },
}
#[cfg(all(feature = "bwa-index", target_os = "linux", target_arch = "x86_64"))]
pub struct FermiLiteAssemblyHandler {
    pub aligner_index_file: String,
    pub max_fastq_size: i32,
    pub fastq_dir: Option<std::path::PathBuf>,
    pub write_gfas: bool,
    pub pop_variant_bubbles: bool,
    pub remove_shadowed_contigs: bool,
    pub expand_assembly_graph: bool,
    pub z_dropoff: i32,
}
#[cfg(all(feature = "bwa-index", target_os = "linux", target_arch = "x86_64"))]
impl FermiLiteAssemblyHandler {
    pub fn apply(
        &self,
        interval_id: i32,
        reads: &[FastqRead],
    ) -> HtsResult<AlignedAssemblyOrExcuse> {
        self.applyWithIndex(interval_id, reads, &mut None)
    }
    // Keep the verified, sealed reference for this input pass only. Open it
    // lazily so skipped intervals never touch an unused image.
    pub(crate) fn applyWithIndex<R: std::borrow::Borrow<FastqRead>>(
        &self,
        interval_id: i32,
        reads: &[R],
        cache: &mut Option<BwaMemIndex>,
    ) -> HtsResult<AlignedAssemblyOrExcuse> {
        use std::{fs::File, io::BufWriter, time::Instant};
        let skip = |message| {
            Ok(AlignedAssemblyOrExcuse::Excuse {
                interval_id,
                message,
            })
        };
        let size: usize = reads.iter().map(|r| r.borrow().getBases().len()).sum();
        if self.max_fastq_size < 0 || size > self.max_fastq_size as usize {
            return skip(format!("no assembly -- too big ({size} bytes)."));
        }
        let name = formatAssemblyID(interval_id);
        let io_error = |e: io::Error| invalid(format!("Cannot write {name}: {e}"));
        if let Some(dir) = &self.fastq_dir {
            let mut sorted: Vec<_> = reads.iter().map(std::borrow::Borrow::borrow).collect();
            sorted.sort_by(|a, b| {
                a.getHeader()
                    .encode_utf16()
                    .cmp(b.getHeader().encode_utf16())
            });
            let mut out =
                BufWriter::new(File::create(dir.join(format!("{name}.fastq"))).map_err(io_error)?);
            writeFastqStream(&mut out, sorted)?;
            out.flush().map_err(io_error)?;
        }
        let start = Instant::now();
        let graph = crate::fermi_lite_native::create_from_reads(reads, self.pop_variant_bubbles)?;
        let seconds_in_assembly = ((start.elapsed().as_millis() + 500) / 1000) as i32;
        if graph.contigs.is_empty() {
            return skip("no assembly -- no contigs produced by assembler.".to_owned());
        }
        let assembly = reviseAssembly(
            graph,
            self.remove_shadowed_contigs,
            self.expand_assembly_graph,
        )?;
        if let (Some(dir), true) = (&self.fastq_dir, self.write_gfas) {
            let mut out =
                BufWriter::new(File::create(dir.join(format!("{name}.gfa"))).map_err(io_error)?);
            assembly.writeGFA(&mut out).map_err(io_error)?;
            out.flush().map_err(io_error)?;
        }
        let index = match cache {
            Some(index) => index,
            None => cache.insert(BwaMemIndex::openPinnedImage(&self.aligner_index_file)?),
        };
        let mut aligner = BwaMemAligner::new(index)?;
        aligner.setIntraCtgOptions()?;
        aligner.setZDropOption(self.z_dropoff)?;
        let seqs: Vec<_> = assembly
            .contigs
            .iter()
            .map(|c| c.sequence.as_slice())
            .collect();
        let alignments = aligner.alignSeqs(&seqs)?;
        Ok(AlignedAssemblyOrExcuse::Aligned {
            interval_id,
            assembly,
            seconds_in_assembly,
            alignments,
        })
    }
}
#[cfg(test)]
mod tests {
    use super::*;
    #[cfg(all(feature = "bwa-index", target_os = "linux", target_arch = "x86_64"))]
    #[test]
    fn size_limit_and_empty_graph_precede_alignment() {
        let mut handler = FermiLiteAssemblyHandler {
            aligner_index_file: String::new(),
            max_fastq_size: 3,
            fastq_dir: None,
            write_gfas: true,
            pop_variant_bubbles: false,
            remove_shadowed_contigs: false,
            expand_assembly_graph: true,
            z_dropoff: 100,
        };
        let reads =
            crate::sv_fastq_utils::readFastqStream(&b"@r\nACGT\n+\nIIII\n"[..], "input").unwrap();
        assert!(
            matches!(handler.apply(5,&reads).unwrap(),AlignedAssemblyOrExcuse::Excuse{interval_id:5,message} if message=="no assembly -- too big (4 bytes).")
        );
        handler.max_fastq_size = 4;
        assert!(
            matches!(handler.apply(6,&[]).unwrap(),AlignedAssemblyOrExcuse::Excuse{interval_id:6,message} if message=="no assembly -- no contigs produced by assembler.")
        );
    }
    fn make(n: usize) -> Assembly {
        Assembly {
            contigs: (0..n)
                .map(|i| Contig::new(vec![b"ACGT"[i % 4]; 4], Some(vec![1; 4]), 1))
                .collect(),
        }
    }
    fn link(g: &mut Assembly, a: usize, b: usize) {
        g.connect(
            a,
            Connection {
                target: b,
                overlap: 1,
                reverse: false,
                target_reverse: false,
            },
        )
        .unwrap();
    }
    #[test]
    fn phasing_does_not_cross_product_branches() {
        let mut g = make(5);
        for (a, b) in [(0, 2), (1, 2), (2, 3), (2, 4)] {
            link(&mut g, a, b);
        }
        let result = reviseAssembly(g, false, true).unwrap();
        assert_eq!(result.contigs.len(), 4);
        assert!(result
            .contigs
            .iter()
            .all(|x| x.sequence.len() == 7 && x.supporting_reads == 2 && x.coverage.is_none()));
    }
    #[test]
    fn reverse_and_terminal_overlap() {
        let mut g = make(3);
        g.connect(
            0,
            Connection {
                target: 1,
                overlap: 2,
                reverse: false,
                target_reverse: true,
            },
        )
        .unwrap();
        let result = reviseAssembly(g, false, true).unwrap();
        assert_eq!(result.contigs[0].sequence, b"AAAAGG");
        assert_eq!(result.contigs[1].coverage.as_deref(), Some(&[1u8; 4][..]));
    }
    #[test]
    fn traversal_stops_after_one_cycle_and_checks_bounds() {
        let mut g = make(3);
        for (a, b) in [(0, 1), (1, 2), (2, 0)] {
            link(&mut g, a, b);
        }
        let result = expandAssemblyGraph(g.clone()).unwrap();
        assert_eq!(result.contigs.len(), 1);
        assert_eq!(result.contigs[0].sequence, b"AAAACCCGGGAAA");
        g.contigs[0].connections[0].overlap = 5;
        assert!(expandAssemblyGraph(g).is_err());
    }
    #[test]
    fn circular_contraction_preserves_earlier_links() {
        let mut g = make(3);
        for (a, b) in [(0, 1), (1, 2), (2, 0)] {
            link(&mut g, a, b);
        }
        let out = reviseAssembly(g, false, true).unwrap();
        assert_eq!(out.contigs.len(), 1);
        assert_eq!(out.contigs[0].supporting_reads, 12);
        assert_eq!(out.contigs[0].sequence.len(), 37);
    }
    #[test]
    fn shadow_filter_rewires_surviving_targets() {
        let mut g = make(3);
        g.contigs[0] = Contig::new(vec![b'A'; 100], None, 1);
        g.contigs[1] = Contig::new(vec![b'T'; 101], None, 2);
        g.contigs[0].sequence[51] = b'C';
        link(&mut g, 0, 2);
        link(&mut g, 1, 2);
        let result = removeShadowedContigs(g).unwrap();
        assert_eq!(result.contigs.len(), 2);
        assert_eq!(result.contigs[0].connections[0].target, 1);
        assert_eq!(result.contigs[1].connections.len(), 1);
        assert_eq!(result.contigs[1].connections[0].target, 0);
    }
}
