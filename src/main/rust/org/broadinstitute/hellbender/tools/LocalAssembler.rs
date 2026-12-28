//! LocalAssembler.java. PairWalker collection and output of ordered local
//! structural-variant graphs. Graph discovery is a separate stage.
#![allow(non_snake_case)]
use crate::{
    failure::{Failure, HtsResult},
    io_utils::write_buffered_stream,
    pair_walker::PairConsumer,
    queryname_sam::sam_error,
    read_walker_native::{library::mate_unmapped, mapped},
};
use ruhtsjdk::htsjdk::{
    io::{HtsPath, IOPath},
    samtools::{Cigar, CigarElement, CigarOperator, SAMRecord, SAMRecordBuffer},
};
use std::{
    cmp::Ordering,
    collections::{HashMap, HashSet},
    io::{self, Write},
};

pub const QMIN_DEFAULT: i8 = 25;
pub const MIN_THIN_OBS_DEFAULT: i32 = 4;
pub const MIN_GAPFILL_COUNT_DEFAULT: i32 = 3;
pub const TOO_MANY_TRAVERSALS_DEFAULT: i32 = 100_000;
pub const TOO_MANY_SCAFFOLDS_DEFAULT: i32 = 50_000;
pub const MIN_SV_SIZE_DEFAULT: i32 = 50;
pub const KSIZE: usize = 31;

// After trimming, the only read properties consumed by LocalAssembler are
// getBasesNoCopy() and getBaseQualitiesNoCopy(). Retain their array handles.
pub struct Read {
    bases: Option<SAMRecordBuffer>,
    qualities: Option<SAMRecordBuffer>,
}

impl Read {
    fn retain(read: &SAMRecord) -> Self {
        Self { bases: read.getReadBasesBuffer(), qualities: read.getBaseQualitiesBuffer() }
    }
    pub fn getBasesNoCopy(&self) -> &[u8] {
        self.bases.as_ref().map_or(&[], SAMRecordBuffer::as_slice)
    }
    pub fn getBaseQualitiesNoCopy(&self) -> &[u8] {
        self.qualities.as_ref().map_or(&[], SAMRecordBuffer::as_slice)
    }
}

#[derive(Default)]
pub struct LocalAssembler {
    pub reads: Vec<Read>,
}

impl PairConsumer for LocalAssembler {
    fn apply(&mut self, mut read: SAMRecord, mut mate: SAMRecord) -> HtsResult<()> {
        Self::trimOverruns(&mut read, &mut mate)?;
        self.reads.push(Read::retain(&read));
        self.reads.push(Read::retain(&mate));
        Ok(())
    }
    fn applyUnpaired(&mut self, read: &SAMRecord) -> HtsResult<()> {
        self.reads.push(Read::retain(read));
        Ok(())
    }
}

impl LocalAssembler {
    pub fn requiresIntervals(&self) -> bool { true }

    pub fn trimOverruns(read: &mut SAMRecord, mate: &mut SAMRecord) -> HtsResult<()> {
        if !mapped(read) || !mapped(mate)
            || read.getReadNegativeStrandFlag() == mate.getReadNegativeStrandFlag()
        {
            return Ok(());
        }
        // Java compares the mate position recorded on the first read.
        let start = if mate_unmapped(read) { 0 } else { read.getMateAlignmentStart() };
        if read.getAlignmentStart().wrapping_sub(start).wrapping_abs() > 1 {
            return Ok(());
        }
        let a = read.getCigar().map_err(sam_error)?.getReferenceLength();
        let b = mate.getCigar().map_err(sam_error)?.getReferenceLength();
        if a.wrapping_sub(b).wrapping_abs() > 1 {
            return Ok(());
        }
        if mate.getReadNegativeStrandFlag() {
            Self::trimClips(read, mate)
        } else {
            Self::trimClips(mate, read)
        }
    }

    fn trimClips(fwd: &mut SAMRecord, rev: &mut SAMRecord) -> HtsResult<()> {
        use CigarOperator::{H, M, S};
        let forward = fwd.getCigar().map_err(sam_error)?.getCigarElements();
        let reverse = rev.getCigar().map_err(sam_error)?.getCigarElements();
        let missing = || Failure(3, "java.lang.IndexOutOfBoundsException: Index -1 out of bounds for length 0".into());
        let last = *forward.last().ok_or_else(missing)?;
        let revLast = *reverse.last().ok_or_else(missing)?;
        let first = reverse[0];
        if forward[0].getOperator() != M || last.getOperator() != S
            || first.getOperator() != S || revLast.getOperator() != M
        {
            return Ok(());
        }
        fn trimmed(bytes: &[u8], n: usize, leading: bool) -> HtsResult<Vec<u8>> {
            let remaining = bytes.len().checked_sub(n).ok_or_else(|| {
                let (lo, hi) = if leading { (n as i64, bytes.len() as i64) }
                    else { (0, bytes.len() as i64 - n as i64) };
                Failure(3, format!("java.lang.IllegalArgumentException: {lo} > {hi}"))
            })?;
            Ok(if leading { bytes[n..].to_vec() } else { bytes[..remaining].to_vec() })
        }
        for (record, clip, leading) in [(fwd, last, false), (rev, first, true)] {
            let n = clip.getLength() as usize;
            let bases = trimmed(record.getReadBases().unwrap_or_default(), n, leading)?;
            record.setReadBases(bases);
            if let Some(q) = record.getBaseQualities().filter(|q| !q.is_empty()) {
                let qualities = trimmed(q, n, leading)?;
                record.setBaseQualities(qualities);
            }
            let mut ops = record.getCigar().map_err(sam_error)?.getCigarElements().to_vec();
            let i = if leading { 0 } else { ops.len() - 1 };
            ops[i] = CigarElement::new(clip.getLength(), H).map_err(|e| Failure(3, e))?;
            record.setCigar(Cigar::fromCigarElements(ops));
        }
        Ok(())
    }
}

// Stable object identity is independent of the display ID and the order
// in which nodes are visited when emitting GFA.
#[derive(Clone, Copy, PartialEq, Eq, Hash)]
pub struct Contig {
    pub index: usize,
    pub reverse: bool,
}

pub struct ContigImpl {
    pub id: i32,
    pub sequence: Vec<u8>,
    pub maxObservations: i32,
    pub firstObservations: i32,
    pub lastObservations: i32,
    pub isCycleMember: bool,
    pub successors: Vec<Contig>,
    pub predecessors: Vec<Contig>,
}

impl Contig {
    pub fn rc(self) -> Self { Self { reverse: !self.reverse, ..self } }
    pub fn canonical(self) -> Self { Self { reverse: false, ..self } }
    pub fn getId(self, contigs: &[ContigImpl]) -> i32 {
        let id = contigs[self.index].id;
        if self.reverse { !id } else { id }
    }
    fn toRef(self, contigs: &[ContigImpl], out: &mut impl Write) -> io::Result<()> {
        write!(out, "c{}{}", contigs[self.index].id, if self.reverse { '-' } else { '+' })
    }
    fn adjacent(self, contigs: &[ContigImpl], successors: bool)
        -> impl DoubleEndedIterator<Item = Contig> + '_
    {
        let c = &contigs[self.index];
        let list = if successors != self.reverse { &c.successors } else { &c.predecessors };
        (0..list.len()).map(move |i| {
            if self.reverse { list[list.len() - 1 - i].rc() } else { list[i] }
        })
    }
}

#[derive(Clone)]
pub struct Traversal {
    contigs: Vec<Contig>,
    minMaxObservations: i32,
}

impl Traversal {
    pub fn new(contigs: Vec<Contig>, graph: &[ContigImpl]) -> HtsResult<Self> {
        let mut minMaxObservations = i32::MAX;
        if contigs.is_empty() {
            return Err(Failure(3, "null or empty list of contigs in traversal".into()));
        }
        for c in &contigs {
            let node = graph.get(c.index).ok_or_else(|| Failure(3, "Unknown contig".into()))?;
            minMaxObservations = minMaxObservations.min(node.maxObservations);
        }
        Ok(Self { contigs, minMaxObservations })
    }
    pub fn getContigs(&self) -> &[Contig] { &self.contigs }
    pub fn getMinMaxObservations(&self) -> i32 { self.minMaxObservations }
    pub fn rc(&self) -> Self {
        Self {
            contigs: self.contigs.iter().rev().map(|c| c.rc()).collect(),
            minMaxObservations: self.minMaxObservations,
        }
    }
    pub fn getSequenceLength(&self, graph: &[ContigImpl]) -> i32 {
        self.contigs.iter().fold((KSIZE - 1) as i32, |len, c| {
            len.wrapping_add(graph[c.index].sequence.len() as i32).wrapping_sub((KSIZE - 1) as i32)
        })
    }

    fn getSequence(&self, graph: &[ContigImpl], out: &mut impl Write) -> io::Result<()> {
        for (i, c) in self.contigs.iter().enumerate() {
            let seq = &graph[c.index].sequence;
            let skip = if i == 0 { 0 } else { KSIZE - 1 };
            if c.reverse {
                // SequenceRC is a view. Reflect the offset before complementing.
                for &base in seq[..seq.len() - skip].iter().rev() {
                    let complement = match base.to_ascii_uppercase() {
                        b'A' => b'T', b'C' => b'G', b'G' => b'C', b'T' => b'A', _ => b'N',
                    };
                    out.write_all(&[complement])?;
                }
            } else {
                out.write_all(&seq[skip..])?;
            }
        }
        Ok(())
    }
}

pub struct AssemblyTooComplexException;

pub struct Output<'a> {
    pub assemblyName: &'a str,
    pub gfaFile: Option<&'a str>,
    pub fastaFile: Option<&'a str>,
    pub noScaffolding: bool,
    pub tooManyScaffolds: i32,
    pub minSVSize: i32,
}

fn createBufferedWriter(
    raw: &str, kind: &str,
    print: impl FnOnce(&mut io::BufWriter<&mut dyn Write>) -> io::Result<()>,
) -> HtsResult<()> {
    let failure = || Failure(2, format!("Failed to write {kind}-file {raw}"));
    let path = HtsPath::new(raw).map_err(|_| failure())?;
    let file = path.toPath().map_err(|_| failure())?;
    write_buffered_stream(file, raw.ends_with(".gz") || raw.ends_with(".GZ"), print)
        .map_err(|_| failure())
}

fn writeEdge(
    graph: &[ContigImpl], contig: Contig, successor: Contig, out: &mut impl Write,
) -> io::Result<()> {
    let length = graph[contig.index].sequence.len();
    let overlap = KSIZE - 1;
    out.write_all(b"E\t*\t")?;
    contig.toRef(graph, out)?;
    out.write_all(b"\t")?;
    successor.toRef(graph, out)?;
    writeln!(out, "\t{}\t{length}$\t0\t{overlap}\t{overlap}M", length - overlap)
}

fn writeContig(
    graph: &[ContigImpl], first: Contig, marked: &mut [bool], out: &mut impl Write,
) -> io::Result<()> {
    // Delay the edge until after its successor, even when the successor was
    // already visited. Predecessors are visited only after all outgoing edges.
    enum Action { Visit(Contig), Edge(Contig, Contig) }
    let mut stack = vec![Action::Visit(first)];
    while let Some(action) = stack.pop() {
        let c = match action {
            Action::Visit(c) => c,
            Action::Edge(c, next) => {
                writeEdge(graph, c, next, out)?;
                continue;
            }
        };
        if std::mem::replace(&mut marked[c.index], true) { continue; }
        let node = &graph[c.canonical().index];
        write!(out, "S\tc{}\t{}\t", node.id, node.sequence.len())?;
        out.write_all(&node.sequence)?;
        writeln!(out, "\tMO:i:{}\tFO:i:{}\tLO:i:{}",
            node.maxObservations, node.firstObservations, node.lastObservations)?;
        for prev in c.adjacent(graph, false).rev() {
            if !marked[prev.index] { stack.push(Action::Visit(prev)); }
        }
        for next in c.adjacent(graph, true).rev() {
            stack.push(Action::Edge(c, next));
            if !marked[next.index] { stack.push(Action::Visit(next)); }
        }
    }
    Ok(())
}

fn writeGFA(path: &str, graph: &[ContigImpl], traversals: &[Traversal]) -> HtsResult<()> {
    // Sort the roots only. Links and traversals retain their object identity.
    let mut order: Vec<_> = (0..graph.len()).collect();
    order.sort_by_key(|&i| graph[i].id);
    let mut marked = vec![false; graph.len()];
    createBufferedWriter(path, "gfa", |out| {
        out.write_all(b"H\tVN:Z:2.0\n")?;
        for index in order {
            if !marked[index] {
                writeContig(graph, Contig { index, reverse: false }, &mut marked, out)?;
            }
        }
        for path in traversals {
            out.write_all(b"O\t*\t")?;
            for (i, &contig) in path.getContigs().iter().enumerate() {
                if i != 0 { out.write_all(b" ")?; }
                contig.toRef(graph, out)?;
            }
            out.write_all(b"\n")?;
        }
        Ok(())
    })
}

fn writeTraversals(
    path: &str, name: &str, graph: &[ContigImpl], traversals: &[Traversal],
) -> HtsResult<()> {
    createBufferedWriter(path, "fasta", |out| {
        for (i, traversal) in traversals.iter().enumerate() {
            write!(out, ">{name}_t{} ", i + 1)?;
            for (j, c) in traversal.getContigs().iter().enumerate() {
                if j > 0 { out.write_all(b"+")?; }
                write!(out, "c{}{}", graph[c.index].id, if c.reverse { "RC" } else { "" })?;
            }
            out.write_all(b"\n")?;
            traversal.getSequence(graph, out)?;
            out.write_all(b"\n")?;
        }
        Ok(())
    })
}

impl Output<'_> {
    /// Output portion of onTraversalSuccess. Scaffolding starts only after
    /// successful GFA close. Failure of traversal itself creates no GFA.
    pub fn writeAssembly(
        &self,
        graph: &[ContigImpl],
        traversals: Result<Vec<Traversal>, AssemblyTooComplexException>,
    ) -> HtsResult<()> {
        for node in graph {
            if node.sequence.len() < KSIZE || !node.sequence.is_ascii()
                || node.predecessors.iter().chain(&node.successors).any(|c| c.index >= graph.len())
            {
                return Err(Failure(3, "Invalid LocalAssembler contig".into()));
            }
        }
        let name = self.assemblyName;
        let fasta = self.fastaFile.map(str::to_owned).unwrap_or_else(|| format!("{name}.fa.gz"));
        let Ok(mut traversals) = traversals else {
            if crate::command_line_program_native::warnEnabled() {
                eprintln!("WARN  LocalAssembler - Assembly too complex to traverse.  Writing contigs as traversals to fasta-file");
            }
            let singles = (0..graph.len()).map(|index| {
                Traversal::new(vec![Contig { index, reverse: false }], graph)
            }).collect::<HtsResult<Vec<_>>>()?;
            return writeTraversals(&fasta, name, graph, &singles);
        };
        validatePaths(graph, &traversals)?;
        let gfa = self.gfaFile.map(str::to_owned).unwrap_or_else(|| format!("{name}.gfa.gz"));
        writeGFA(&gfa, graph, &traversals)?;
        if !self.noScaffolding {
            // Java passes the same mutable list into createScaffolds.
            // On overflow, the FASTA fallback sees its filtered contents.
            match createScaffolds(graph, &mut traversals, self.tooManyScaffolds, self.minSVSize)? {
                Ok(scaffolds) => {
                    validatePaths(graph, &scaffolds)?;
                    return writeTraversals(&fasta, name, graph, &scaffolds);
                }
                Err(AssemblyTooComplexException) => {
                    if crate::command_line_program_native::warnEnabled() {
                        eprintln!("WARN  LocalAssembler - Assembly too complex for scaffolding. Writing traversals to fasta-file");
                    }
                }
            }
        }
        writeTraversals(&fasta, name, graph, &traversals)
    }
}

fn validatePaths(graph: &[ContigImpl], traversals: &[Traversal]) -> HtsResult<()> {
    if traversals.iter().flat_map(Traversal::getContigs).any(|c| c.index >= graph.len()) {
        return Err(Failure(3, "Unknown LocalAssembler contig in traversal".into()));
    }
    Ok(())
}

impl Traversal {
    pub fn getFirstContig(&self) -> Contig { self.contigs[0] }
    pub fn getLastContig(&self) -> Contig { self.contigs[self.contigs.len() - 1] }
    pub fn isInextensible(&self, graph: &[ContigImpl]) -> bool {
        graph[self.getLastContig().index].isCycleMember
    }

    fn combineOverlappers(
        graph: &[ContigImpl], a: &Self, b: &Self, overlapLen: usize,
    ) -> HtsResult<Self> {
        if overlapLen > a.contigs.len() || overlapLen > b.contigs.len()
            || a.contigs[a.contigs.len() - overlapLen..] != b.contigs[..overlapLen]
        {
            return Err(Failure(3, "combining non-overlapping traversals".into()));
        }
        let mut contigs = Vec::with_capacity(a.contigs.len() + b.contigs.len() - overlapLen);
        contigs.extend_from_slice(&a.contigs);
        contigs.extend_from_slice(&b.contigs[overlapLen..]);
        Self::new(contigs, graph)
    }

    fn combine(graph: &[ContigImpl], a: &Self, b: &Self) -> HtsResult<Self> {
        Self::combineOverlappers(graph, a, b, 1)
    }
}

struct TraversalEndpointComparator<'a>(&'a [ContigImpl]);
impl TraversalEndpointComparator<'_> {
    fn compare(&self, a: &Traversal, b: &Traversal) -> Ordering {
        let id = |c: Contig| c.getId(self.0);
        id(a.getFirstContig()).cmp(&id(b.getFirstContig()))
            .then_with(|| id(a.getLastContig()).cmp(&id(b.getLastContig())))
            .then_with(|| b.minMaxObservations.cmp(&a.minMaxObservations))
            .then_with(|| {
                let end = a.contigs.len().min(b.contigs.len()) - 1;
                for i in 1..end {
                    let cmp = id(a.contigs[i]).cmp(&id(b.contigs[i]));
                    if cmp != Ordering::Equal { return cmp; }
                }
                a.contigs.len().cmp(&b.contigs.len())
            })
    }
}

fn isTriviallyDifferent(
    graph: &[ContigImpl], a: &Traversal, b: &Traversal, minSVSize: i32,
) -> HtsResult<bool> {
    let first = a.getFirstContig();
    let last = a.getLastContig();
    if first != b.getFirstContig() || last != b.getLastContig() { return Ok(false); }
    let interior = |path: &Traversal| path.getSequenceLength(graph)
        .wrapping_sub(graph[first.index].sequence.len() as i32)
        .wrapping_sub(graph[last.index].sequence.len() as i32);
    let (len1, len2) = (interior(a), interior(b));
    if len1.wrapping_sub(len2).wrapping_abs() >= minSVSize { return Ok(false); }
    let maxInteriorSize = len1.max(len2);
    if maxInteriorSize < minSVSize { return Ok(true); }

    let rowLen = a.contigs.len() - 1;
    let nRows = b.contigs.len() - 1;
    if rowLen == 0 || nRows == 0 {
        return Err(Failure(3, "java.lang.IndexOutOfBoundsException: empty traversal interior".into()));
    }
    let mut prev = vec![0i32; rowLen];
    let mut cur = vec![0i32; rowLen];
    for j in 1..nRows {
        let id2 = b.contigs[j].getId(graph);
        for i in 1..rowLen {
            let c = a.contigs[i];
            cur[i] = if c.getId(graph) == id2 {
                let extend = a.contigs[i - 1].getId(graph) == b.contigs[j - 1].getId(graph);
                let len = graph[c.index].sequence.len() as i32;
                prev[i - 1].wrapping_add(if extend { len.wrapping_sub((KSIZE - 1) as i32) } else { len })
            } else {
                cur[i - 1].max(prev[i])
            };
        }
        std::mem::swap(&mut prev, &mut cur);
    }
    Ok(maxInteriorSize.wrapping_sub(prev[rowLen - 1]) < minSVSize)
}

fn removeTriviallyDifferentTraversals(
    graph: &[ContigImpl], paths: &mut Vec<Traversal>, minSVSize: i32,
) -> HtsResult<()> {
    if paths.is_empty() { return Ok(()); }
    let cmp = TraversalEndpointComparator(graph);
    let mut ordered = Vec::with_capacity(2 * paths.len());
    for path in paths.drain(..) {
        let rc = path.rc();
        ordered.push(path);
        ordered.push(rc);
    }
    // TreeSet.add keeps the first representative of each comparator class.
    ordered.sort_by(|a, b| cmp.compare(a, b));
    ordered.dedup_by(|a, b| cmp.compare(a, b) == Ordering::Equal);
    let mut kept = Vec::with_capacity(ordered.len());
    for path in ordered {
        if let Some(previous) = kept.last() {
            if isTriviallyDifferent(graph, previous, &path, minSVSize)? { continue; }
        }
        kept.push(path);
    }
    // The second iterator removes from the set being queried. Given both
    // orientations, the earlier one disappears. A self-match removes itself.
    let mut removed = vec![false; kept.len()];
    for (i, path) in kept.iter().enumerate() {
        let rc = path.rc();
        if let Ok(j) = kept.binary_search_by(|p| cmp.compare(p, &rc)) {
            if !removed[j] { removed[i] = true; }
        }
    }
    paths.extend(kept.into_iter().zip(removed).filter_map(|(p, removed)| (!removed).then_some(p)));
    Ok(())
}

type FirstContigs = HashMap<Contig, Vec<(usize, bool)>>;

fn walkTraversals(
    graph: &[ContigImpl], traversal: Traversal, touched: &mut [bool],
    startingContigSet: &mut HashSet<Contig>, byFirst: &FirstContigs,
    all: &[Traversal], extensions: &mut Vec<Traversal>,
) -> HtsResult<()> {
    let first = traversal.getFirstContig();
    let candidates = byFirst.get(&traversal.getLastContig());
    if startingContigSet.contains(&first) || traversal.isInextensible(graph) || candidates.is_none() {
        extensions.push(traversal);
        return Ok(());
    }
    startingContigSet.insert(first);
    for &(i, reverse) in candidates.unwrap() {
        touched[i] = true;
        let reversed;
        let extension = if reverse {
            reversed = all[i].rc();
            &reversed
        } else { &all[i] };
        let next = Traversal::combine(graph, &traversal, extension)?;
        walkTraversals(graph, next, touched, startingContigSet, byFirst, all, extensions)?;
    }
    startingContigSet.remove(&first);
    Ok(())
}

fn expandTraversal(
    graph: &[ContigImpl], index: usize, touched: &mut [bool], byFirst: &FirstContigs,
    all: &[Traversal], limit: i32, scaffolds: &mut Vec<Traversal>,
) -> HtsResult<bool> {
    let path = &all[index];
    touched[index] = true;
    let mut seen = HashSet::new();
    let mut down = Vec::new();
    let mut up = Vec::new();
    walkTraversals(graph, path.clone(), touched, &mut seen, byFirst, all, &mut down)?;
    walkTraversals(graph, path.rc(), touched, &mut seen, byFirst, all, &mut up)?;
    for path in &mut up { *path = path.rc(); }
    for right in &down {
        for left in &up {
            if limit <= 0 || scaffolds.len() >= limit as usize { return Ok(false); }
            scaffolds.push(Traversal::combineOverlappers(graph, left, right, path.contigs.len())?);
        }
    }
    Ok(true)
}

fn createScaffolds(
    graph: &[ContigImpl], paths: &mut Vec<Traversal>, limit: i32, minSVSize: i32,
) -> HtsResult<Result<Vec<Traversal>, AssemblyTooComplexException>> {
    removeTriviallyDifferentTraversals(graph, paths, minSVSize)?;
    let mut byFirst = FirstContigs::with_capacity(paths.len());
    for (i, p) in paths.iter().enumerate() {
        byFirst.entry(p.getFirstContig()).or_default().push((i, false));
        byFirst.entry(p.getLastContig().rc()).or_default().push((i, true));
    }
    let mut scaffolds = Vec::with_capacity(paths.len());
    let mut touched = vec![false; paths.len()];
    for i in 0..paths.len() {
        if !touched[i] && !expandTraversal(graph, i, &mut touched, &byFirst, paths, limit, &mut scaffolds)? {
            return Ok(Err(AssemblyTooComplexException));
        }
    }
    Ok(Ok(scaffolds))
}
