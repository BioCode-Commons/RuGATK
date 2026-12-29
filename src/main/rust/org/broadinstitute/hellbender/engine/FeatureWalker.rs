//! Local FeatureWalker traversal shared by the depth tools.
#![allow(non_snake_case)]
use crate::{
    block_compressed_interval_stream::Reader,
    copy_number_argument_validation_utils::integer,
    copy_number_sample_metadata::SampleMetadata,
    count_codec,
    depth_evidence::DepthEvidence,
    depth_evidence_bci_codec,
    failure::{Failure, HtsResult},
    rd_codec,
    reference_context_native::ReferenceContext,
    required_interval_argument_collection::collectionWithFiles,
    simple_interval::SimpleInterval,
    sv_features_header::SVFeaturesHeader,
    variant_walker::native::user,
};
use ruhtsjdk::htsjdk::{
    io::{HtsPath, IOPath},
    samtools::{
        util::{BlockCompressedInputStream, IOUtil},
        SAMSequenceDictionary, SAMSequenceRecord,
    },
    tribble::{
        index::{tabix::TabixIndex, Index, IndexFactory},
        readers::{LineIteratorImpl, SynchronousLineReader},
    },
};
use rupicard_barclay::argparser::command_line_argument_parser::{
    ArgumentSpec as Spec, CommandLineArgumentParser, ParsedArguments,
};
use std::{
    ffi::OsStr,
    fs::File,
    io::Read,
    path::{Path, PathBuf},
};

pub(crate) const OPTIONS: &[Spec<'static>] = &[
    Spec::new("sequence-dictionary", "", false, false),
    Spec::new("disable-sequence-dictionary-validation", "", true, false),
    Spec::new("reference", "R", false, false).taggable(),
    crate::optional_interval_argument_collection::OptionalIntervalArgumentCollection::INTERVALS,
    Spec::new("exclude-intervals", "XL", false, true).suppress_file_expansion(),
    Spec::new("interval-set-rule", "isr", false, false),
    Spec::new("interval-merging-rule", "imr", false, false),
    Spec::new("interval-padding", "ip", false, false),
    Spec::new("interval-exclusion-padding", "ixp", false, false),
    Spec::new("tmp-dir", "", false, false).taggable(),
    Spec::new("QUIET", "", true, false),
    Spec::new("verbosity", "", false, false),
];
#[derive(Clone, Copy, Eq, PartialEq)]
pub enum DrivingType {
    SimpleCount,
    DepthEvidence,
    CountsOrDepth,
}

type Lines = LineIteratorImpl<SynchronousLineReader<Box<dyn Read>>>;
pub enum Input {
    Text(Lines),
    Binary(Box<Reader>),
}
pub struct FeatureWalker {
    pub input: Input,
    path: PathBuf,
    output: Option<HtsPath>,
    pub header: SVFeaturesHeader,
    pub dictionary: Option<SAMSequenceDictionary>,
    pub level: i32,
    regions: Option<Vec<SimpleInterval>>,
}

impl FeatureWalker {
    pub fn output(&self) -> HtsResult<&HtsPath> {
        self.output.as_ref().ok_or_else(|| {
            Failure(
                1,
                "Argument output was missing: Argument 'output' is required".into(),
            )
        })
    }

    pub fn instanceMain(
        args: &[impl AsRef<OsStr>],
        fields: &[Spec<'static>],
        input: &str,
        kind: DrivingType,
        run: fn(Self, &ParsedArguments) -> HtsResult<()>,
    ) -> HtsResult<()> {
        let raw = args
            .iter()
            .map(|a| {
                a.as_ref()
                    .to_str()
                    .map(str::to_owned)
                    .ok_or("Invalid UTF-8 argument")
            })
            .collect::<Result<Vec<_>, _>>()?;
        let mut specs = fields.to_vec();
        specs.extend_from_slice(OPTIONS);
        let parsed = CommandLineArgumentParser::new(&specs)
            .parseArguments(&raw)
            .map_err(|e| Failure(1, e.message))?;
        crate::command_line_program_native::checkTempDir(
            crate::queryname_sam::scalarGATKPath(&parsed, "tmp-dir")
        )?;
        let level = integer(&parsed, "compression-level", 4)?;
        if !(0..=9).contains(&level) {
            return Err(Failure(
                1,
                format!(
                    "Argument compression-level has a bad value: {level}. allowed range [0, 9]."
                ),
            ));
        }
        let body = || {
            run(
                Self::initializeFeatures(&parsed, input, kind, level)?,
                &parsed,
            )
        };
        crate::gkl_bgzf::with_compression(crate::gkl_bgzf::Level::Writer, false, body)
    }

    pub(crate) fn getBestAvailableSequenceDictionary(
        args: &ParsedArguments,
    ) -> HtsResult<Option<SAMSequenceDictionary>> {
        let master = args
            .get("sequence-dictionary")
            .map(crate::reference_utils_native::loadFastaDictionary)
            .transpose()?;
        let reference = if let Some(r) = args.get("reference") {
            let reference = HtsPath::new(r).map_err(user)?;
            let context = ReferenceContext::new(reference.toPath().map_err(user)?)?;
            let dict = context.getSequenceDictionary()?.clone();
            context.close()?;
            Some(dict)
        } else {
            None
        };
        if args.get("disable-sequence-dictionary-validation") != Some("true") {
            if let (Some(a), Some(b)) = (&master, &reference) {
                use crate::gatk_tool_native::sequences;
                crate::sequence_dictionary_utils::validateDictionaries(
                    "master sequence dictionary",
                    &sequences(a)?,
                    "reference",
                    &sequences(b)?,
                    false,
                )?;
            }
        }
        Ok(master.or(reference))
    }

    fn initializeFeatures(
        args: &ParsedArguments,
        name: &str,
        kind: DrivingType,
        level: i32,
    ) -> HtsResult<Self> {
        let raw = args.get(name).ok_or_else(|| {
            Failure(
                1,
                format!("Argument {name} was missing: Argument '{name}' is required"),
            )
        })?;
        let file = HtsPath::new(raw).map_err(user)?;
        let path = file.toPath().map_err(user)?;
        let output = args
            .get("output")
            .map(HtsPath::new)
            .transpose()
            .map_err(user)?;
        let mut dictionary = Self::getBestAvailableSequenceDictionary(args)?;
        let isCounts = raw.ends_with(".counts.tsv") || raw.ends_with(".counts.tsv.gz");
        let lower = raw.to_ascii_lowercase();
        let bci = lower.ends_with(".rd.bci");
        let compressed = IOUtil::hasBlockCompressedExtensionPath(path);
        let suffix = if compressed {
            lower.rsplit_once('.').map_or(lower.as_str(), |p| p.0)
        } else {
            &lower
        };
        let rd = suffix.ends_with(".rd.txt") || bci;
        if kind == DrivingType::SimpleCount && rd {
            return Err(user(format!("File {} is of the wrong type. It should contain Features of type SimpleCount, but instead contains Features of type(s): [DepthEvidence]", file.getURIString())));
        }
        let accepted = match kind {
            DrivingType::SimpleCount => isCounts,
            DrivingType::DepthEvidence => rd,
            DrivingType::CountsOrDepth => isCounts || rd,
        };
        if !accepted {
            // Distinguish a recognized but incompatible feature from a file
            // for which the engine cannot select any codec.
            if !lower.ends_with(".bci") {
                crate::feature_manager_native::getCodecForFile(file.getURIString())?;
            }
            return Err(user(format!(
                "File {raw} contains features of the wrong type."
            )));
        }
        let (input, header) = if bci {
            let r = Reader::new(path)?;
            let header = SVFeaturesHeader::new(
                r.header.getClassName(),
                r.header.getVersion(),
                r.header.getDictionary().cloned(),
                r.header.getSampleNames().to_vec(),
            );
            (Input::Binary(Box::new(r)), header)
        } else {
            let mut lines = Self::openText(path, compressed, &mut dictionary)?;
            let header = if isCounts {
                let (h, sample) = count_codec::readSampleHeader(&mut lines)?;
                SVFeaturesHeader::new(
                    "SimpleCount",
                    "unknown",
                    Some(h.getSequenceDictionary().clone()),
                    vec![sample.getSampleName().to_owned()],
                )
            } else {
                let line = if lines.hasNext().map_err(user)? {
                    Some(lines.nextLine().map_err(user)?)
                } else {
                    None
                };
                rd_codec::native::readActualHeader(line.as_deref())?
            };
            (Input::Text(lines), header)
        };
        let regions = if !args.values("intervals").is_empty()
            || !args.values("exclude-intervals").is_empty()
        {
            // PrintReadCounts declares its driving path as GATKPath. In contrast,
            // a FeatureInput argument registers an additional dictionary and no
            // single index can be selected when both sources are present.
            if dictionary.is_none() && !bci && !compressed && kind != DrivingType::SimpleCount {
                let index = format!("{}.idx", path.display());
                if Path::new(&index).exists() {
                    let idx = IndexFactory::loadIndex(&index).map_err(user)?;
                    dictionary = Some(Self::indexDictionary(&idx)?);
                }
            }
            let dict = dictionary
                .as_ref()
                .or_else(|| if bci { header.getDictionary() } else { None });
            let indexed =
                bci || compressed || PathBuf::from(format!("{}.idx", path.display())).exists();
            Some(Self::resolveFeatureIntervals(args, dict, indexed, raw)?)
        } else {
            None
        };
        Ok(Self {
            input,
            path: path.to_path_buf(),
            output,
            header,
            dictionary,
            level,
            regions,
        })
    }

    pub(crate) fn resolveFeatureIntervals(
        args: &ParsedArguments,
        dictionary: Option<&SAMSequenceDictionary>,
        indexed: bool,
        raw: &str,
    ) -> HtsResult<Vec<SimpleInterval>> {
        Self::resolveFeatureIntervalsWithWarnings(args, dictionary, indexed, raw, false)
    }

    pub(crate) fn resolveFeatureIntervalsWithWarnings(
        args: &ParsedArguments,
        dictionary: Option<&SAMSequenceDictionary>,
        indexed: bool,
        raw: &str,
        warn_unknown: bool,
    ) -> HtsResult<Vec<SimpleInterval>> {
        let dict = dictionary
            .ok_or_else(|| user("We require a sequence dictionary from a reference, a source of reads, or a source of variants to process intervals.  Since reference and reads files generally contain sequence dictionaries, this error most commonly occurs for VariantWalkers that do not require a reference or reads.  You can fix the problem by passing a reference file with a sequence dictionary via the -R argument or you can run the tool UpdateVCFSequenceDictionary on your vcf."))?;
        if !indexed {
            return Err(user(format!("Input {raw} must support random access to enable traversal by intervals. If it's a file, please index it using the bundled tool IndexFeatureFile")));
        }
        let specs = args
            .values("intervals")
            .iter()
            .map(String::as_str)
            .collect::<Vec<_>>();
        let mut collection = collectionWithFiles(&specs, args, dict)?;
        collection.warnOnUnknownLength = warn_unknown && crate::command_line_program_native::warnEnabled();
        collection.getTraversalParameters(dict)
    }

    pub(crate) fn indexDictionary(index: &impl Index) -> HtsResult<SAMSequenceDictionary> {
        let mut dict = SAMSequenceDictionary::new();
        for name in index.getSequenceNames() {
            dict.addSequence(SAMSequenceRecord::new(name, 0).map_err(user)?)
                .map_err(user)?;
        }
        Ok(dict)
    }

    pub(crate) fn openText(
        path: &Path,
        compressed: bool,
        dictionary: &mut Option<SAMSequenceDictionary>,
    ) -> HtsResult<Lines> {
        let file = File::open(path).map_err(user)?;
        let source: Box<dyn Read> = if compressed {
            let index = PathBuf::from(format!("{}.tbi", path.display()));
            if !index.exists() {
                return Err(user(format!("An index is required but was not found for file {}. Support for unindexed block-compressed files has been temporarily disabled. Try running IndexFeatureFile on the input.", path.display())));
            }
            let tabix = TabixIndex::fromPath(index).map_err(user)?;
            if dictionary.is_none() {
                *dictionary = Some(Self::indexDictionary(&tabix)?);
            }
            Box::new(BlockCompressedInputStream::new(file))
        } else {
            Box::new(file)
        };
        Ok(LineIteratorImpl::new(SynchronousLineReader::new(source)))
    }

    pub fn traverseCounts(
        &mut self,
        mut apply: impl FnMut(crate::simple_count::SimpleCount) -> HtsResult<()>,
    ) -> HtsResult<()> {
        if let Some(regions) = &self.regions {
            return crate::feature_interval_iterator_native::queryText(
                &self.path,
                regions,
                count_codec::decodeCount,
                |f| (f.getContig(), f.getStart(), f.getEnd()),
                apply,
            );
        }
        loop {
            let Input::Text(lines) = &mut self.input else {
                return Err(user("Expected count records"));
            };
            if !lines.hasNext().map_err(user)? {
                break;
            }
            if let Some(c) = count_codec::decodeCount(&lines.nextLine().map_err(user)?)? {
                apply(c)?;
            }
        }
        Ok(())
    }
    /// Borrow instead of transferring ownership when apply never retains a
    /// feature. Interval queries still use the index and normal deduplication.
    pub fn traverseDepthRef(
        &mut self,
        mut apply: impl FnMut(&DepthEvidence) -> HtsResult<()>,
    ) -> HtsResult<()> {
        if self.regions.is_some() {
            return self.traverseDepth(|feature| apply(&feature));
        }
        let mut record = DepthEvidence::new(String::new(), 0, 0, Vec::new());
        match &mut self.input {
            Input::Text(lines) => {
                while lines.hasNext().map_err(user)? {
                    if rd_codec::native::decodeInto(&lines.nextLine().map_err(user)?, &mut record)?
                    {
                        apply(&record)?;
                    }
                }
            }
            Input::Binary(reader) => {
                while reader.hasNext() {
                    depth_evidence_bci_codec::decodeInto(reader, &mut record)?;
                    apply(&record)?;
                }
            }
        }
        Ok(())
    }

    pub fn traverseDepth(
        &mut self,
        mut apply: impl FnMut(DepthEvidence) -> HtsResult<()>,
    ) -> HtsResult<()> {
        if let Some(regions) = &self.regions {
            match &mut self.input {
                Input::Text(_) => {
                    return crate::feature_interval_iterator_native::queryText(
                        &self.path,
                        regions,
                        rd_codec::native::decode,
                        |f| (f.getContig(), f.getStart(), f.getEnd()),
                        apply,
                    )
                }
                Input::Binary(reader) => {
                    let mut previous = None;
                    for q in regions {
                        reader.query(q.getContig(), q.getStart(), q.getEnd(), |f| {
                            if crate::feature_interval_iterator_native::featureIsNovel(
                                previous,
                                f.getContig(),
                                f.getStart(),
                                f.getEnd(),
                            ) {
                                apply(f)?;
                            }
                            Ok(())
                        })?;
                        previous = Some(q);
                    }
                    return Ok(());
                }
            }
        }
        loop {
            let feature = match &mut self.input {
                Input::Text(lines) => {
                    if !lines.hasNext().map_err(user)? {
                        break;
                    }
                    let Some(f) = rd_codec::native::decode(&lines.nextLine().map_err(user)?)?
                    else {
                        continue;
                    };
                    f
                }
                Input::Binary(r) => {
                    if !r.hasNext() {
                        break;
                    }
                    depth_evidence_bci_codec::decode(r)?
                }
            };
            apply(feature)?;
        }
        Ok(())
    }
}
