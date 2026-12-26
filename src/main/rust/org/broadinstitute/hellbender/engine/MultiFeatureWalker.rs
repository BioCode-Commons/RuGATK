//! MultiFeatureWalker.java. A feature index may drive interval selection
//! without supplying a header dictionary for the resulting evidence.
#![allow(non_snake_case)]
use crate::{
    block_compressed_interval_stream::Reader, depth_evidence::DepthEvidence,
    depth_evidence_bci_codec, failure::HtsResult, feature_interval_iterator_native,
    feature_walker::{FeatureWalker, Input}, rd_codec, read_walker_native::ReadsPathDataSource,
    simple_interval::SimpleInterval, sv_features_header::SVFeaturesHeader,
    variant_walker::native::user,
};
use ruhtsjdk::htsjdk::{
    io::{HtsPath, IOPath}, samtools::{util::IOUtil, SAMSequenceDictionary as Dictionary},
};
use rupicard_barclay::argparser::command_line_argument_parser::ParsedArguments;
use std::{collections::VecDeque, path::{Path, PathBuf}};

type Key = (i32, i32, i32);

struct DictSource {
    source: String,
    dictionary: Dictionary,
}

fn betterDictionary(
    current: &mut Option<DictSource>, source: &str, dictionary: &Dictionary,
) -> HtsResult<()> {
    if let Some(cur) = current {
        let larger = dictionary.getSequences().len() > cur.dictionary.getSequences().len();
        let (small, name, large, other) = if larger {
            (&cur.dictionary, cur.source.as_str(), dictionary, source)
        } else {
            (dictionary, source, &cur.dictionary, cur.source.as_str())
        };
        let mut last = -1;
        let mut previous = "";
        for record in small.getSequences() {
            let contig = record.getSequenceName().unwrap_or_default();
            let index = large.getSequenceIndex(contig);
            if index < 0 {
                return Err(user(format!("Contig {contig} in the dictionary read from {name} does not appear in the larger dictionary read from {other}")));
            }
            if index <= last {
                return Err(user(format!("Contigs out of order: Contig {contig} comes before contig {previous} in the dictionary read from {other}, but follows it in the dictionary read from {name}")));
            }
            previous = contig;
            last = index;
        }
        if !larger { return Ok(()); }
    }
    *current = Some(DictSource { source: source.into(), dictionary: dictionary.clone() });
    Ok(())
}

pub(crate) trait MultiFeature: ruhtsjdk::htsjdk::tribble::Feature + Sized {
    const NAME: &'static str;
    const HAS_TEXT_HEADER: bool = false;
    fn decode(line: &str) -> HtsResult<Option<Self>>;
    fn decodeBinary(reader: &mut Reader) -> HtsResult<Self>;
}

impl MultiFeature for DepthEvidence {
    const NAME: &'static str = "DepthEvidence";
    const HAS_TEXT_HEADER: bool = true;
    fn decode(line: &str) -> HtsResult<Option<Self>> { rd_codec::native::decode(line) }
    fn decodeBinary(r: &mut Reader) -> HtsResult<Self> { depth_evidence_bci_codec::decode(r) }
}

// Java PriorityQueue compares coordinates only. In particular, when a
// record ties another source at the same position a source index is not
// a secondary key. This matters for discordant pairs, which are emitted
// directly instead of being sorted by sample within a locus.
#[derive(Default)]
struct MergingIterator(Vec<(Key, usize)>);

impl MergingIterator {
    fn addEntry(&mut self, entry: (Key, usize)) {
        let mut i = self.0.len();
        self.0.push(entry);
        while i > 0 {
            let parent = (i-1)/2;
            if self.0[parent].0 <= entry.0 { break; }
            self.0.swap(i, parent);
            i = parent;
        }
    }

    fn next(&mut self) -> Option<(Key, usize)> {
        if self.0.is_empty() { return None; }
        let first = self.0.swap_remove(0);
        let mut i = 0;
        while i < self.0.len()/2 {
            let mut child = 2*i+1;
            if child+1 < self.0.len() && self.0[child+1].0 < self.0[child].0 { child += 1; }
            if self.0[i].0 <= self.0[child].0 { break; }
            self.0.swap(i,child);
            i = child;
        }
        Some(first)
    }
}

struct PQContext<F> {
    input: Input,
    header: SVFeaturesHeader,
    path: PathBuf,
    raw: String,
    indexed: bool,
    indexDictionary: Option<Dictionary>,
    selected: VecDeque<F>,
    nextRegion: usize,
    next: Option<F>,
}

impl<F: MultiFeature> PQContext<F> {
    fn open(raw: &str) -> HtsResult<Self> {
        let file = HtsPath::new(raw).map_err(user)?;
        let path = file.toPath().map_err(user)?.to_path_buf();
        if !path.try_exists().map_err(user)? {
            return Err(user(format!("Couldn't read file {}. Error was: It doesn't exist.",file.getURIString())));
        }
        let compressed = IOUtil::hasBlockCompressedExtensionPath(&path);
        let mut indexDictionary = None;
        let binary = raw.to_ascii_lowercase().ends_with(".bci");
        let (input,header) = if binary {
            let reader = Reader::new(&path)?;
            let h = &reader.header;
            if h.getClassName() != F::NAME {
                return Err(user(format!("can't use {raw} to read {} features -- it contains {} features",F::NAME,h.getClassName())));
            }
            let header = SVFeaturesHeader::new(h.getClassName(), h.getVersion(),
                h.getDictionary().cloned(), h.getSampleNames().to_vec());
            (Input::Binary(Box::new(reader)), header)
        } else {
            let mut lines = FeatureWalker::openText(&path, compressed, &mut indexDictionary)?;
            let header = if F::HAS_TEXT_HEADER {
                let first = if lines.hasNext().map_err(user)? {
                    Some(lines.nextLine().map_err(user)?)
                } else { None };
                rd_codec::native::readActualHeader(first.as_deref())?
            } else { SVFeaturesHeader::new(F::NAME, "unknown", None, Vec::new()) };
            (Input::Text(lines),header)
        };
        let indexed = binary || compressed || Path::new(&format!("{}.idx", path.display())).exists();
        Ok(Self { input, header, path, raw:raw.to_owned(), indexed, indexDictionary,
            selected:VecDeque::new(), nextRegion:0, next:None })
    }

    fn nextSequential(&mut self) -> HtsResult<Option<F>> {
        match &mut self.input {
            Input::Binary(reader) => reader.hasNext().then(|| F::decodeBinary(reader)).transpose(),
            Input::Text(lines) => {
                while lines.hasNext().map_err(user)? {
                    if let Some(row) = F::decode(&lines.nextLine().map_err(user)?)? {
                        return Ok(Some(row));
                    }
                }
                Ok(None)
            }
        }
    }

    fn nextIndexed(&mut self, intervals: &[SimpleInterval]) -> HtsResult<Option<F>> {
        loop {
            if let Some(row) = self.selected.pop_front() { return Ok(Some(row)); }
            let Some(q) = intervals.get(self.nextRegion) else { return Ok(None); };
            let previous = self.nextRegion.checked_sub(1).map(|n| &intervals[n]);
            self.nextRegion += 1;
            let selected = &mut self.selected;
            let collect = |row: F| {
                if feature_interval_iterator_native::featureIsNovel(
                    previous, row.getContig().unwrap_or_default(), row.getStart(), row.getEnd(),
                ) { selected.push_back(row); }
                Ok(())
            };
            match &mut self.input {
                Input::Binary(reader) => reader.queryTyped(q.getContig(), q.getStart(), q.getEnd(), F::decodeBinary, collect)?,
                Input::Text(_) => feature_interval_iterator_native::queryText(
                    &self.path, std::slice::from_ref(q), F::decode,
                    |f| (f.getContig().unwrap_or_default(), f.getStart(), f.getEnd()), collect,
                )?,
            }
        }
    }

    fn advance(
        &mut self, intervals: Option<&[SimpleInterval]>, dictionary: &Dictionary,
    ) -> HtsResult<Option<Key>> {
        self.next = if let Some(intervals) = intervals {
            self.nextIndexed(intervals)?
        } else { self.nextSequential()? };
        Ok(self.next.as_ref().map(|f| (
            dictionary.getSequenceIndex(f.getContig().unwrap_or_default()), f.getStart(), f.getEnd(),
        )))
    }
}

pub(crate) struct MultiFeatureWalker<F: MultiFeature> {
    inputs: Vec<PQContext<F>>,
    pub(crate) dictionary: Dictionary,
    pub(crate) samples: Vec<String>,
    intervals: Option<Vec<SimpleInterval>>,
}

impl<F: MultiFeature> MultiFeatureWalker<F> {
    pub(crate) fn setDictionaryAndSamples(
        args: &ParsedArguments<'_>, files: &[String],
    ) -> HtsResult<Self> {
        let mut inputs = Vec::new();
        for raw in files {
            if !inputs.iter().any(|src:&PQContext<F>| src.raw == *raw) {
                inputs.push(PQContext::open(raw)?);
            }
        }
        let mut dict = FeatureWalker::getBestAvailableSequenceDictionary(args)?
            .map(|dictionary| DictSource {
                source:if args.get("sequence-dictionary").is_some() {
                    "sequence-dictionary".into()
                } else { "reference".into() },
                dictionary,
            });
        if args.get("sequence-dictionary").is_some() {
            if let Some(raw) = args.get("reference") {
                use crate::reference_context_native::ReferenceContext;
                let file = HtsPath::new(raw).map_err(user)?;
                let reference = ReferenceContext::new(file.toPath().map_err(user)?)?;
                betterDictionary(&mut dict, "reference", reference.getSequenceDictionary()?)?;
                reference.close()?;
            }
        }
        if !args.values("input").is_empty() {
            let reads = ReadsPathDataSource::new(args, args.get("reference").map(Path::new))?;
            betterDictionary(&mut dict, "read-source", reads.getHeader().getSequenceDictionary())?;
        }
        let intervals = if args.values("intervals").is_empty() && args.values("exclude-intervals").is_empty() {
            None
        } else {
            let single = (inputs.len() == 1).then(|| &inputs[0]);
            let dictionary = dict.as_ref().map(|d| &d.dictionary)
                .or_else(|| single.and_then(|i| i.header.getDictionary().or(i.indexDictionary.as_ref())));
            Some(FeatureWalker::resolveFeatureIntervals(args, dictionary, true, "")?)
        };
        let mut samples = Vec::new();
        for src in &inputs {
            if let Some(dictionary) = src.header.getDictionary() {
                betterDictionary(&mut dict, &src.raw, dictionary)?;
            }
            samples.extend(src.header.getSampleNames().iter().cloned());
        }
        let dictionary = dict.ok_or_else(|| user(
            "No dictionary found.  Provide one as --sequence-dictionary or --reference."
        ))?.dictionary;
        samples.sort_by(|x,y| x.encode_utf16().cmp(y.encode_utf16()));
        samples.dedup();
        Ok(Self { inputs, dictionary, samples, intervals })
    }

    pub(crate) fn traverse(
        &mut self, mut apply: impl FnMut(F, &SVFeaturesHeader) -> HtsResult<()>,
    ) -> HtsResult<()> {
        let mut queue = MergingIterator::default();
        let intervals = self.intervals.as_deref();
        for (i,src) in self.inputs.iter_mut().enumerate() {
            if intervals.is_some() && !src.indexed {
                return Err(user(format!("Input {} must support random access to enable traversal by intervals. If it's a file, please index it using the bundled tool IndexFeatureFile",src.raw)));
            }
            if let Some(key) = src.advance(intervals, &self.dictionary)? {
                queue.addEntry((key, i));
            }
        }
        while let Some((key,i)) = queue.next() {
            let src = &mut self.inputs[i];
            let row = src.next.take().expect("queued feature");
            if let Some(next) = src.advance(intervals, &self.dictionary)? {
                if next < key {
                    let f = src.next.as_ref().expect("advanced source");
                    return Err(user(format!("inputs are not sorted at {}:{}", f.getContig().unwrap_or_default(),f.getStart())));
                }
                queue.addEntry((next,i));
            }
            apply(row, &src.header)?;
        }
        Ok(())
    }
}
