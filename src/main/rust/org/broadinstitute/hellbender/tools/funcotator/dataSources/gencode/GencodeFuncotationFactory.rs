use super::{
    exon::determineSegmentExonPosition, selection::Selection, unsupported, user, AnnotatedInterval,
    HtsResult,
};
use crate::gtf_codec::GencodeGtfFeature;
use ruhtsjdk::htsjdk::tribble::index::{Index, IndexFactory};
use std::{
    collections::{BTreeMap, BTreeSet},
    fs::File,
    io::{BufRead, BufReader, Read, Seek, SeekFrom},
    path::Path,
};

pub(super) struct Exon {
    pub start: i32,
    pub end: i32,
    pub number: usize,
}
pub(super) struct Tx {
    pub id: String,
    pub(super) name: String,
    pub(super) start: i32,
    pub(super) end: i32,
    pub reverse: bool,
    pub exons: Vec<Exon>,
    pub level: i32,
    pub coding: bool,
    pub length: i32,
    pub appris: usize,
    pub mane: bool,
    pub(super) gene_coding: bool,
    pub(super) lincrna: bool,
    pub(super) cds: Vec<(i32, i32)>,
    pub(super) stop_codon: Vec<(i32, i32)>,
    pub(super) utr: Vec<(i32, i32)>,
    pub(super) start_codon: Vec<(i32, i32)>,
}
impl Tx {
    fn overlaps(&self, start: i32, end: i32) -> bool {
        self.start <= end && self.end >= start
    }
    // Segment breakpoints are scored as a reference-to-reference substitution.
    pub fn classification(&self, p: i32, window: i32) -> i32 {
        let in_range = |&(s, e): &(i32, i32)| s <= p && p <= e;
        if self.start_codon.iter().any(in_range) {
            return 3;
        }
        if self.utr.iter().any(in_range) {
            return 6;
        }
        for (i, exon) in self.exons.iter().enumerate() {
            if (i != 0 && (p - exon.start).abs() <= window)
                || (i + 1 != self.exons.len() && (p - exon.end).abs() <= window)
            {
                return 4;
            }
            if p >= exon.start && p <= exon.end {
                return if self.coding { 5 } else { 4 };
            }
        }
        if self.gene_coding {
            7
        } else {
            4
        }
    }
}

fn getApprisRank(line: &str) -> usize {
    const RANKS: &[&str] = &[
        "appris_principal",
        "appris_principal_1",
        "appris_principal_2",
        "appris_principal_3",
        "appris_principal_4",
        "appris_principal_5",
        "appris_alternative_1",
        "appris_alternative_2",
        "appris_candidate_highest_score",
        "appris_candidate_longest_ccds",
        "appris_candidate_ccds",
        "appris_candidate_longest_seq",
        "appris_candidate_longest",
        "appris_candidate",
    ];
    line.split(';')
        .filter_map(|part| part.trim().strip_prefix("tag \"")?.strip_suffix('"'))
        .filter_map(|tag| RANKS.iter().position(|&x| x == tag))
        .min()
        .unwrap_or(usize::MAX)
}
pub(super) struct GencodeFuncotationFactory {
    transcripts: BTreeMap<String, Vec<Tx>>,
    // The variant cache holds one contig at a time. Only queries with
    // field overrides need to distinguish a gene hit from a transcript hit.
    genes: Vec<(i32, i32)>,
}
impl GencodeFuncotationFactory {
    pub fn new(source: &Path, segments: &[AnnotatedInterval]) -> HtsResult<Self> {
        let mut ranges = BTreeMap::<&str, (i32, i32)>::new();
        for seg in segments {
            let entry = ranges
                .entry(seg.getContig())
                .or_insert((seg.getStart(), seg.getEnd()));
            entry.0 = entry.0.min(seg.getStart());
            entry.1 = entry.1.max(seg.getEnd());
        }
        let index = Self::loadIndex(source)?;
        let mut input = File::open(source).map_err(user)?;
        Self::readRanges(&mut input, &index, ranges, false, false)
    }

    fn loadIndex(source: &Path) -> HtsResult<impl Index> {
        IndexFactory::loadIndex(&format!("{}.idx", source.display())).map_err(user)
    }
    fn readRanges(
        input: &mut File,
        index: &impl Index,
        ranges: BTreeMap<&str, (i32, i32)>,
        variants: bool,
        retain_genes: bool,
    ) -> HtsResult<Self> {
        let mut genes = Vec::new();
        let mut transcripts = BTreeMap::<String, Vec<Tx>>::new();
        for (contig, (lo, hi)) in ranges {
            if !index.containsChromosome(contig) {
                continue;
            }
            let list = transcripts.entry(contig.to_owned()).or_default();
            let mut previous = 0u64;
            for block in index.getBlocks(contig, lo - 1, hi).map_err(user)? {
                let start = u64::try_from(block.getStartPosition())
                    .map_err(user)?
                    .max(previous);
                let end = u64::try_from(block.getEndPosition()).map_err(user)?;
                if end <= start {
                    continue;
                }
                previous = end;
                input.seek(SeekFrom::Start(start)).map_err(user)?;
                let mut reader = BufReader::new((&mut *input).take(end - start));
                let mut raw = String::new();
                let mut current = None;
                loop {
                    raw.clear();
                    if reader.read_line(&mut raw).map_err(user)? == 0 {
                        break;
                    }
                    if raw.starts_with('#') {
                        continue;
                    }
                    let mut columns = raw.split('\t');
                    if columns.next() != Some(contig) {
                        continue;
                    }
                    let Some(kind) = columns.nth(1) else {
                        return Err(user("Malformed GTF feature"));
                    };
                    if kind == "gene" {
                        if retain_genes {
                            let gene = GencodeGtfFeature::create(raw.trim_end(), genes.len() + 1)?;
                            genes.push((gene.pos.getStart(), gene.pos.getEnd()));
                        }
                        current = None;
                        continue;
                    }
                    if kind == "transcript" {
                        current = None;
                        let row = GencodeGtfFeature::create(raw.trim_end(), list.len() + 1)?;
                        if !row.hasBasicTag || row.pos.getStart() > hi || row.pos.getEnd() < lo {
                            continue;
                        }
                        let attr = |name: &str| {
                            row.attrs.get(name).map(String::as_str).unwrap_or_default()
                        };
                        let id = attr("transcript_id");
                        if id.is_empty() {
                            return Err(unsupported("GENCODE transcript with no transcript ID"));
                        }
                        let tx = Tx {
                            id: id.to_owned(),
                            name: attr("gene_name").to_owned(),
                            start: row.pos.getStart(),
                            end: row.pos.getEnd(),
                            reverse: raw.split('\t').nth(6) == Some("-"),
                            exons: Vec::new(),
                            level: attr("level").parse().unwrap_or(0),
                            coding: attr("transcript_type") == "protein_coding",
                            gene_coding: attr("gene_type") == "protein_coding",
                            lincrna: matches!(attr("gene_type"), "lincRNA" | "macro_lncRNA"),
                            cds: Vec::new(),
                            stop_codon: Vec::new(),
                            length: 0,
                            appris: getApprisRank(&raw),
                            mane: raw.contains("tag \"MANE_Select\"")
                                || raw.contains("tag \"MANE_Plus_Clinical\""),
                            utr: Vec::new(),
                            start_codon: Vec::new(),
                        };
                        current = Some(list.len());
                        list.push(tx);
                    } else if let Some(which) = current {
                        if !matches!(kind, "exon" | "UTR" | "start_codon")
                            && !(variants && matches!(kind, "CDS" | "stop_codon"))
                        {
                            continue;
                        }
                        let ord = list.len() + 1;
                        let tx = &mut list[which];
                        let row = GencodeGtfFeature::create(raw.trim_end(), ord)?;
                        if row.attrs.get("transcript_id") != Some(&tx.id) {
                            return Err(unsupported("non-grouped GENCODE transcript"));
                        }
                        let start = row.pos.getStart();
                        let end = row.pos.getEnd();
                        match kind {
                            "exon" => {
                                tx.length += end - start + 1;
                                let number = row
                                    .attrs
                                    .get("exon_number")
                                    .and_then(|n| n.parse().ok())
                                    .ok_or_else(|| user("Missing GENCODE exon_number"))?;
                                tx.exons.push(Exon { start, end, number });
                            }
                            "UTR" => tx.utr.push((start, end)),
                            "CDS" => tx.cds.push((start, end)),
                            "stop_codon" => tx.stop_codon.push((start, end)),
                            _ => tx.start_codon.push((start, end)),
                        }
                    }
                }
            }
            for tx in list {
                tx.exons.sort_by_key(|e| e.start);
            }
        }
        Ok(Self { transcripts, genes })
    }

    pub fn createSegmentFuncotations(
        &self,
        segment: &AnnotatedInterval,
        mode: &Selection,
    ) -> [String; 5] {
        let txs = self
            .transcripts
            .get(segment.getContig())
            .map(Vec::as_slice)
            .unwrap_or_default();
        let start = segment.getStart();
        let end = segment.getEnd();
        let mut genes = BTreeSet::new();
        let mut left = None;
        let mut right = None;
        for tx in txs.iter().filter(|t| t.overlaps(start, end)) {
            genes.insert(tx.name.as_str());
            if tx.overlaps(start, start)
                && left.is_none_or(|other| mode.compare(tx, other, start).is_lt())
            {
                left = Some(tx);
            }
            if tx.overlaps(end, end)
                && right.is_none_or(|other| mode.compare(tx, other, end).is_lt())
            {
                right = Some(tx);
            }
        }
        let l = left.map(|t| determineSegmentExonPosition(t, segment).segmentStartExonOverlap);
        let r = right.map(|t| determineSegmentExonPosition(t, segment).segmentEndExonOverlap);
        [
            genes.into_iter().collect::<Vec<_>>().join(","),
            left.map(|t| t.name.clone()).unwrap_or_default(),
            right.map(|t| t.name.clone()).unwrap_or_default(),
            l.unwrap_or_default(),
            r.unwrap_or_default(),
        ]
    }
}

/// A single indexed look-ahead window. The final transcript in a window may span
/// beyond its right edge; only reuse the window if both flanks are covered.
pub(super) struct VariantCache<I> {
    input: File,
    index: I,
    low: i32,
    high: i32,
    cache: GencodeFuncotationFactory,
}

pub(super) fn open(source: &Path) -> HtsResult<VariantCache<impl Index>> {
    let index = IndexFactory::loadIndex(&format!("{}.idx", source.display())).map_err(user)?;
    Ok(VariantCache {
        input: File::open(source).map_err(user)?,
        index,
        low: 1,
        high: 0,
        cache: GencodeFuncotationFactory {
            transcripts: BTreeMap::new(),
            genes: Vec::new(),
        },
    })
}

impl<I: Index> VariantCache<I> {
    pub(super) fn query(
        &mut self,
        contig: &str,
        low: i32,
        high: i32,
        lookahead: i32,
        retain_genes: bool,
    ) -> HtsResult<(&[Tx], &[(i32, i32)])> {
        if !self.cache.transcripts.contains_key(contig) || low < self.low || high > self.high {
            self.low = low;
            self.high = high.saturating_add(lookahead);
            self.cache = GencodeFuncotationFactory::readRanges(
                &mut self.input,
                &self.index,
                BTreeMap::from([(contig, (self.low, self.high))]),
                true,
                retain_genes,
            )?;
            if !self.cache.transcripts.contains_key(contig) {
                self.cache.transcripts.insert(contig.to_owned(), Vec::new());
            }
        }
        Ok((
            self.cache
                .transcripts
                .get(contig)
                .map(Vec::as_slice)
                .unwrap_or_default(),
            &self.cache.genes,
        ))
    }
}

/// FAI coordinates for the GENCODE transcript coding sequence. Resolve the
/// transcript accession (the first pipe-separated token), not the gene ID.
struct MappedTranscriptIdInfo {
    offset: u64,
    width: u64,
    line: u64,
    cds_start: usize,
    cds_end: usize,
    utr_end: Option<usize>,
}
pub(super) struct TranscriptFasta {
    fasta: File,
    index: std::collections::HashMap<String, MappedTranscriptIdInfo>,
}
impl TranscriptFasta {
    pub(super) fn open(fasta: &Path) -> HtsResult<Self> {
        let input = File::open(format!("{}.fai", fasta.display())).map_err(user)?;
        let mut index = std::collections::HashMap::new();
        for raw in BufReader::new(input).lines() {
            let line = raw.map_err(user)?;
            let mut columns = line.split('\t');
            let mut tokens = columns.next().unwrap_or_default().split('|');
            let id = tokens.next().unwrap_or_default();
            let mut number =
                || -> HtsResult<u64> { columns.next().unwrap_or_default().parse().map_err(user) };
            let len = number()? as usize;
            let mut entry = MappedTranscriptIdInfo {
                offset: number()?,
                width: number()?,
                line: number()?,
                cds_start: 0,
                cds_end: len,
                utr_end: None,
            };
            if entry.width == 0 || entry.line < entry.width {
                return Err(user("Invalid GENCODE FASTA line width"));
            }
            for token in tokens {
                if let Some((a, b)) = token.strip_prefix("CDS:").and_then(|s| s.split_once('-')) {
                    entry.cds_start = a.parse::<usize>().map_err(user)?.saturating_sub(1);
                    entry.cds_end = b.parse().map_err(user)?;
                }
                if let Some((_, b)) = token.strip_prefix("UTR5:").and_then(|s| s.split_once('-')) {
                    entry.utr_end = Some(b.parse().map_err(user)?);
                }
            }
            if entry.cds_start > entry.cds_end || entry.cds_end > len {
                return Err(user("Invalid GENCODE coding interval"));
            }
            index.insert(id.to_string(), entry);
        }
        Ok(Self {
            fasta: File::open(fasta).map_err(user)?,
            index,
        })
    }
    pub(super) fn utrLength(&self, id: &str, extra: usize) -> Option<usize> {
        self.index
            .get(id)
            .map(|t| t.utr_end.map_or(0, |n| n + extra))
    }
    pub(super) fn codingLength(&self, id: &str) -> Option<usize> {
        self.index.get(id).map(|t| t.cds_end - t.cds_start)
    }
    pub(super) fn codingSequence(
        &mut self,
        id: &str,
        start: usize,
        end: usize,
    ) -> HtsResult<Option<Vec<u8>>> {
        let Some(t) = self.index.get(id) else {
            return Ok(None);
        };
        if end > t.cds_end - t.cds_start || end < start {
            return Err(unsupported("coding allele runs beyond transcript sequence"));
        }
        let mut idx = (t.cds_start + start) as u64;
        let mut out = vec![0; end - start];
        let mut remaining = &mut out[..];
        while !remaining.is_empty() {
            let column = idx % t.width;
            let count = remaining.len().min((t.width - column) as usize);
            self.fasta
                .seek(SeekFrom::Start(t.offset + idx / t.width * t.line + column))
                .map_err(user)?;
            self.fasta
                .read_exact(&mut remaining[..count])
                .map_err(user)?;
            idx += count as u64;
            remaining = &mut remaining[count..];
        }
        out.make_ascii_uppercase();
        Ok(Some(out))
    }
}
