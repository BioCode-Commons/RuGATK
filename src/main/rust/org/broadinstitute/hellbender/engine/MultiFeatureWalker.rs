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

/// MultiFeatureWalker's traversal has a different contract from MultiVariantWalker.
/// Retain the original header per source, do not merge equal-position variants,
/// and use the end coordinate when ordering tied starts.
#[cfg(feature = "preview-file-tools")]
pub(crate) mod variants {
    use super::{betterDictionary, DictSource, Dictionary, Key, MergingIterator};
    use crate::{
        failure::{Failure, HtsResult},
        feature_input::native::FeatureInput,
        feature_interval_iterator_native::{queryFailure, queryFeatures},
        feature_manager_native::{getCodecForFile, Codec},
        feature_walker::FeatureWalker,
        gatk_tool_native::{load_master_for_reads, InputHeaders},
        index_utils_native::{createSequenceDictionaryFromFeatureIndex, warnMissingDictionary},
        main_program::ToolUsage,
        queryname_sam::scalarGATKPath,
        read_walker_native::ReadsPathDataSource,
        reference_context_native::ReferenceContext,
        required_interval_argument_collection::checkIndex,
        simple_interval::SimpleInterval,
        variant_walker::native::user,
    };
    use ruhtsjdk::htsjdk::{
        io::{HtsPath, IOPath},
        samtools::{
            util::{Interval, Locatable},
            SAMFileHeader,
        },
        tribble::{bed::FullBEDFeature, AbstractFeatureReader, Feature, FeatureReader},
        variant::{variantcontext::VariantContext, vcf::VCFHeader},
    };
    use rupicard_barclay::argparser::command_line_argument_parser::ParsedArguments;
    use std::{cell::OnceCell, io, sync::Arc};

    pub enum WalkedFeature {
        Variant(VariantContext),
        Bed(FullBEDFeature, String),
        Interval(Interval),
    }

    impl WalkedFeature {
        fn location(&self) -> &dyn Locatable {
            match self {
                Self::Variant(v) => v,
                Self::Bed(feature, _) => feature,
                Self::Interval(i) => i,
            }
        }
    }

    type Tribble<F, H> = Box<dyn FeatureReader<Record = F, Header = H>>;
    type Iter<'a> = Box<dyn Iterator<Item = io::Result<WalkedFeature>> + 'a>;

    enum Reader {
        Variants(Tribble<VariantContext, Arc<VCFHeader>>),
        Bed(Tribble<FullBEDFeature, ()>),
        Intervals(Tribble<Interval, SAMFileHeader>),
    }

    fn stream<'a, F: Feature + 'static, H: 'static>(
        reader: &'a mut Tribble<F, H>,
        intervals: Option<&'a [SimpleInterval]>,
        wrap: fn(F) -> WalkedFeature,
    ) -> io::Result<Iter<'a>> {
        let records = match intervals {
            None => reader.iterator()?,
            Some([q]) => reader.query(q.getContig(), q.getStart(), q.getEnd())?,
            Some(ranges) => {
                let records = queryFeatures(reader.as_mut(), ranges, |r, q| {
                    r.query(q.getContig(), q.getStart(), q.getEnd())
                });
                return Ok(Box::new(records.map(move |item| item.map(wrap))));
            }
        };
        Ok(Box::new(records.map(move |item| item.map(wrap))))
    }

    struct Source<'a> {
        input: FeatureInput<'a>,
        reader: Reader,
        indexed: bool,
        dictionary: Option<Dictionary>,
        index_dictionary: OnceCell<Option<Dictionary>>,
    }

    impl Source<'_> {
        fn getSequenceDictionary(&self) -> HtsResult<Option<&Dictionary>> {
            if let Some(d) = self.dictionary.as_ref().filter(|d| !d.isEmpty()) {
                return Ok(Some(d));
            }
            if !self.indexed {
                return Ok(None);
            }
            let file = self.input.asHtsPath();
            if let Some(cached) = self.index_dictionary.get() {
                // GATKTool may request dictionaries again during validation.
                // Preserve its diagnostic without reading the same index again.
                warnMissingDictionary(file.getURIString());
                return Ok(cached.as_ref());
            }
            let dict = createSequenceDictionaryFromFeatureIndex(
                file.toPath().map_err(user)?,
                file.getURIString(),
            )?;
            Ok(self.index_dictionary.get_or_init(|| dict).as_ref())
        }
    }

    fn getAllSequenceDictionaries<'a>(sources: &'a [Source<'_>]) -> HtsResult<Vec<&'a Dictionary>> {
        sources
            .iter()
            .filter_map(|s| s.getSequenceDictionary().transpose())
            .collect()
    }

    pub(crate) struct VariantFeatures<'a> {
        sources: Vec<Source<'a>>,
        dictionary: Dictionary,
        intervals: Option<Vec<SimpleInterval>>,
    }

    fn initializeFeatures<'a>(
        inputs: Vec<FeatureInput<'a>>,
        temp: Option<&std::path::Path>,
    ) -> HtsResult<Vec<Source<'a>>> {
        let mut sources: Vec<Source<'a>> = Vec::with_capacity(inputs.len());
        for input in inputs {
            if sources.iter().any(|source| source.input == input) {
                continue;
            }
            let file = input.asHtsPath();
            let path = file.toPath().map_err(user)?;
            let uri = file.getURIString();
            let codec_temp = if sources.is_empty() { temp } else { None };
            crate::feature_manager_native::checkFeatureInput(codec_temp, path, uri)?;
            let on_error = |err| {
                #[cfg(feature = "gkl-bgzf")]
                {
                    crate::multi_variant_walker_native::featureReaderError(path, err)
                }
                #[cfg(not(feature = "gkl-bgzf"))]
                {
                    user(err)
                }
            };
            let mut reader = match getCodecForFile(uri)? {
                Codec::Vcf(codec) => Reader::Variants(
                    AbstractFeatureReader::getFeatureReaderWithRequirement(uri, codec, false)
                        .map_err(on_error)?,
                ),
                Codec::Vcf3(codec) => Reader::Variants(
                    AbstractFeatureReader::getFeatureReaderWithRequirement(uri, codec, false)
                        .map_err(on_error)?,
                ),
                Codec::Bed(codec) => Reader::Bed(
                    AbstractFeatureReader::getFeatureReaderWithRequirement(
                        input.getRawInputString(), codec, false,
                    )
                    .map_err(on_error)?,
                ),
                Codec::IntervalList(codec) => Reader::Intervals(
                    AbstractFeatureReader::getFeatureReaderWithRequirement(uri, codec, false)
                        .map_err(on_error)?,
                ),
                _ => {
                    return Err(Failure(
                        69,
                        "ExampleMultiFeatureWalker supports local VCF, BED and interval lists."
                            .into(),
                    ))
                }
            };
            let indexed = match &mut reader {
                Reader::Variants(r) => r.hasIndex(),
                Reader::Bed(r) => r.hasIndex(),
                Reader::Intervals(r) => r.hasIndex(),
            }
            .map_err(user)?;
            checkIndex(input.getFeaturePath(), input.getTag(), indexed)?;
            // The list's SAM header decodes the input but is not a VCF
            // dictionary. Its index is eligible for GATKTool validation only.
            let dictionary = match &reader {
                Reader::Variants(r) => r
                    .getHeader()
                    .ok_or_else(|| user("No VCF header found"))?
                    .getSequenceDictionary()
                    .map_err(user)?,
                Reader::Bed(_) | Reader::Intervals(_) => None,
            };
            sources.push(Source {
                input,
                reader,
                indexed,
                dictionary,
                index_dictionary: OnceCell::new(),
            });
        }
        Ok(sources)
    }

    impl<'a> VariantFeatures<'a> {
        pub(crate) fn onStartup(
            args: &'a ParsedArguments<'_>,
            inputs: Vec<FeatureInput<'a>>,
            usage: ToolUsage,
            temp: Option<&std::path::Path>,
        ) -> HtsResult<Self> {
            let master = load_master_for_reads(args)?;
            let file = scalarGATKPath(args, "reference")
                .map(HtsPath::new)
                .transpose()
                .map_err(user)?;
            let path = file
                .as_ref()
                .map(IOPath::toPath)
                .transpose()
                .map_err(user)?;
            let reference = path.map(ReferenceContext::new).transpose()?;
            let mut reads = (!args.values("input").is_empty())
                .then(|| ReadsPathDataSource::open(args, path, true))
                .transpose()?;
            let sources = initializeFeatures(inputs, temp)?;
            let referenceDict = reference
                .as_ref()
                .map(ReferenceContext::getSequenceDictionary)
                .transpose()?;
            let readDict = reads
                .as_ref()
                .map(|r| r.getHeader().getSequenceDictionary());
            let primary = master.as_ref().or(referenceDict).or(readDict);
            // GATKTool resolves intervals before MultiFeatureWalker selects its
            // largest dictionary. A feature dictionary can drive -L only if unique.
            let intervals = if args.values("intervals").is_empty()
                && args.values("exclude-intervals").is_empty()
            {
                None
            } else {
                let best = if let Some(dict) = primary {
                    Some(dict)
                } else {
                    match getAllSequenceDictionaries(&sources)?.as_slice() {
                        [one] => Some(*one),
                        _ => None,
                    }
                };
                let resolved = FeatureWalker::resolveFeatureIntervalsWithWarnings(args, best, true, "", true)
                    .inspect_err(|err| usage.print_read_interval_error_usage(args, err))?;
                (!resolved.is_empty()).then_some(resolved)
            };
            if args.get("disable-sequence-dictionary-validation") != Some("true") {
                let featureDicts = getAllSequenceDictionaries(&sources)?;
                if primary.is_none() {
                    // getBestAvailableSequenceDictionary consults the features
                    // again when there is no master, reference or reads header.
                    for source in &sources {
                        if source.index_dictionary.get().is_some() {
                            warnMissingDictionary(source.input.asHtsPath().getURIString());
                        }
                    }
                }
                InputHeaders::validate_feature_headers(
                    master.as_ref(),
                    referenceDict,
                    readDict,
                    reads.as_ref().is_some_and(|r| r.has_cram),
                    &featureDicts,
                )?;
            }
            let dictionary =
                Self::setDictionaryAndSamples(master, referenceDict, readDict, &sources)?;
            if let Some(reader) = &mut reads {
                reader.close()?;
            }
            if let Some(reference) = reference {
                reference.close()?;
            }
            Ok(Self {
                sources,
                dictionary,
                intervals,
            })
        }

        fn setDictionaryAndSamples(
            master: Option<Dictionary>,
            reference: Option<&Dictionary>,
            reads: Option<&Dictionary>,
            sources: &[Source<'_>],
        ) -> HtsResult<Dictionary> {
            let mut dict = master.map(|dictionary| DictSource {
                source: "sequence-dictionary".into(),
                dictionary,
            });
            if let Some(reference) = reference {
                betterDictionary(&mut dict, "reference", reference)?;
            }
            if let Some(reads) = reads {
                betterDictionary(&mut dict, "read-source", reads)?;
            }
            for source in sources {
                if let Some(header) = source.dictionary.as_ref() {
                    let name = source.input.getName()?.unwrap_or_default();
                    betterDictionary(&mut dict, &name, header)?;
                }
            }
            // Keep sample names in the original VCF headers. This walker prints
            // each feature unchanged and never asks for their sorted union.
            dict.map(|d| d.dictionary).ok_or_else(|| {
                user("No dictionary found.  Provide one as --sequence-dictionary or --reference.")
            })
        }

        pub(crate) fn traverse(
            &mut self,
            mut apply: impl FnMut(WalkedFeature) -> HtsResult<()>,
        ) -> HtsResult<()> {
            let mut queue = MergingIterator::default();
            let mut inputs = Vec::with_capacity(self.sources.len());
            for (i, source) in self.sources.iter_mut().enumerate() {
                let reader = &mut source.reader;
                if self.intervals.is_some() && !source.indexed {
                    return Err(user(format!(
                        "Input {} must support random access to enable traversal by intervals. If it's a file, please index it using the bundled tool IndexFeatureFile",
                        source.input.getRawInputString()
                    )));
                }
                let iterator = match reader {
                    Reader::Variants(r) => {
                        stream(r, self.intervals.as_deref(), WalkedFeature::Variant)
                    }
                    Reader::Bed(r) => stream(r, self.intervals.as_deref(), |feature| {
                        WalkedFeature::Bed(feature, crate::feature_manager_native::bedFeatureLabel())
                    }),
                    Reader::Intervals(r) => {
                        stream(r, self.intervals.as_deref(), WalkedFeature::Interval)
                    }
                }
                .map_err(queryFailure)?;
                let mut context = PQContext {
                    iterator,
                    next: None,
                };
                if let Some(key) = context.advance(&self.dictionary)? {
                    queue.addEntry((key, i));
                }
                inputs.push(context);
            }
            while let Some((key, index)) = queue.next() {
                let src = &mut inputs[index];
                let current = src.next.take().expect("a queued entry has a feature");
                // MergingIterator.next enqueues and checks the successor before
                // exposing the current feature to the tool.
                if let Some(next) = src.advance(&self.dictionary)? {
                    queue.addEntry((next, index));
                    if next < key {
                        let f = src.next.as_ref().expect("advanced source").location();
                        return Err(user(format!(
                            "inputs are not sorted at {}:{}",
                            f.getContig().unwrap_or_default(),
                            f.getStart()
                        )));
                    }
                }
                // The walker constructs its interval after advancing the queue.
                let loc = current.location();
                SimpleInterval::validatePositions(loc.getContig(), loc.getStart(), loc.getEnd())
                    .map_err(|e| crate::queryname_sam::exception(e.class, e.message))?;
                apply(current)?;
            }
            Ok(())
        }

        pub(crate) fn close(mut self) -> HtsResult<()> {
            for source in &mut self.sources {
                match &mut source.reader {
                    Reader::Variants(r) => r.close(),
                    Reader::Bed(r) => r.close(),
                    Reader::Intervals(r) => r.close(),
                }
                .map_err(user)?;
            }
            Ok(())
        }
    }

    struct PQContext<'a> {
        iterator: Iter<'a>,
        next: Option<WalkedFeature>,
    }

    impl PQContext<'_> {
        fn advance(&mut self, dictionary: &Dictionary) -> HtsResult<Option<Key>> {
            self.next = self.iterator.next().transpose().map_err(queryFailure)?;
            Ok(self.next.as_ref().map(|f| {
                let f = f.location();
                (
                    dictionary.getSequenceIndex(f.getContig().unwrap_or_default()),
                    f.getStart(),
                    f.getEnd(),
                )
            }))
        }
    }
}
