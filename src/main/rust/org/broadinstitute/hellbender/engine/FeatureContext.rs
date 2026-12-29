//! Query feature coordinates for the current read, including overlapping sites
//! that begin before the read. Keep feature source order for multi-track input.
#![allow(non_snake_case)]
use crate::{
    auto_closeable_collection::AutoCloseableCollection,
    failure::{Failure, HtsResult},
    feature_manager_native::{getCodecForFile, Codec},
    gatk_tool_native::sequences,
    queryname_sam::sam_error,
    reference_context_native::ReferenceContext,
    required_interval_argument_collection::checkIndex,
    sequence_dictionary_utils::validateDictionaries,
    variant_walker::native::user,
};
use ruhtsjdk::htsjdk::{
    io::{HtsPath, IOPath},
    samtools::{util::Locatable, SAMFileHeader, SAMRecord},
    tribble::{bed::FullBEDFeature, AbstractFeatureReader, FeatureReader},
    variant::vcf::{VCFFileReader, VCFReader},
};
use rupicard_barclay::argparser::command_line_argument_parser::ParsedArguments;

enum Reader {
    Vcf(VCFFileReader),
    Bed(Box<dyn FeatureReader<Record = FullBEDFeature, Header = ()>>),
    Unindexed(String),
}
struct Source {
    reader: Reader,
    contig: String,
    left: i32,
    right: i32,
    // Prefix maxima allow binary search even for nested features.
    spans: Vec<(i32, i32, i32)>,
}
#[doc = include!("DoNotSubclass.rs")]
pub(crate) struct FeatureContext {
    sources: Vec<Source>,
    hits: Vec<(i32, i32)>,
    lookahead: i32,
}
impl Source {
    fn close(self) -> HtsResult<()> {
        match self.reader {
            Reader::Vcf(mut r) => r.close().map_err(user)?,
            Reader::Bed(mut r) => r.close().map_err(user)?,
            Reader::Unindexed(_) => (),
        }
        Ok(())
    }
}
impl FeatureContext {
    fn new(readers: Vec<Reader>, lookahead: i32) -> Self {
        Self {
            sources: readers
                .into_iter()
                .map(|reader| Source {
                    reader,
                    contig: String::new(),
                    left: 0,
                    right: 0,
                    spans: Vec::new(),
                })
                .collect(),
            hits: Vec::new(),
            lookahead,
        }
    }
    pub(crate) fn withVariants(readers: Vec<VCFFileReader>, lookahead: i32) -> Self {
        Self::new(readers.into_iter().map(Reader::Vcf).collect(), lookahead)
    }
    pub(crate) fn forReads(
        args: &ParsedArguments,
        header: &SAMFileHeader,
        reference: &ReferenceContext,
    ) -> HtsResult<Self> {
        // ReadWalker.FEATURE_CACHE_LOOKAHEAD, independent of the Spark join.
        const FEATURE_CACHE_LOOKAHEAD: i32 = 1_000;
        let validate = args.get("disable-sequence-dictionary-validation") != Some("true");
        let mut readers = Vec::new();
        for (i, raw) in args.values("known-sites").iter().enumerate() {
            let spec = HtsPath::new(raw).map_err(user)?;
            let path = spec.toPath().map_err(user)?;
            if !path.exists() {
                return Err(user(format!(
                    "Couldn't read file {}. Error was: It doesn't exist.",
                    spec.getURIString()
                )));
            }
            let tag = args.tags("known-sites").get(i).and_then(Option::as_deref);
            let (indexed, reader) = match getCodecForFile(spec.getURIString())? {
                Codec::Vcf(_) | Codec::Vcf3(_) | Codec::Bcf(_) => {
                    let mut reader = VCFFileReader::withRequirement(path, false).map_err(user)?;
                    let indexed = reader.isQueryable().map_err(user)?;
                    checkIndex(raw, tag, indexed)?;
                    if validate {
                        if let Some(dict) = reader
                            .getFileHeader()
                            .getSequenceDictionary()
                            .map_err(user)?
                        {
                            let features = sequences(&dict)?;
                            validateDictionaries(
                                "reference",
                                &sequences(reference.getSequenceDictionary()?)?,
                                "features",
                                &features,
                                false,
                            )?;
                            validateDictionaries(
                                "reads",
                                &sequences(header.getSequenceDictionary())?,
                                "features",
                                &features,
                                false,
                            )?;
                        }
                    }
                    (indexed, Reader::Vcf(reader))
                }
                Codec::Bed(codec) => {
                    let mut reader =
                        AbstractFeatureReader::getFeatureReaderWithRequirement(raw, codec, false)
                            .map_err(user)?;
                    let indexed = reader.hasIndex().map_err(user)?;
                    checkIndex(raw, tag, indexed)?;
                    (indexed, Reader::Bed(reader))
                }
                _ => {
                    return Err(Failure(
                        69,
                        "Native known sites currently require indexed VCF, BCF, or BED.".into(),
                    ))
                }
            };
            readers.push(if indexed {
                reader
            } else {
                Reader::Unindexed(raw.to_owned())
            });
        }
        Ok(Self::new(readers, FEATURE_CACHE_LOOKAHEAD))
    }

    /// IntervalWalker initializes only variant sources with zero lookahead.
    /// Keep complete records in source order for FeatureContext.getValues.
    pub(crate) fn variantsForInterval(
        &mut self,
        interval: &crate::simple_interval::SimpleInterval,
    ) -> HtsResult<Vec<ruhtsjdk::htsjdk::variant::variantcontext::VariantContext>> {
        let mut values = Vec::new();
        for src in &mut self.sources {
            let Reader::Vcf(reader) = &mut src.reader else {
                return Err(Failure(69, "IntervalWalker requires indexed variant sources".into()));
            };
            let query = reader
                .query(interval.getContig(), interval.getStart(), interval.getEnd())
                .map_err(user)?;
            for record in query {
                values.push(record.map_err(user)?);
            }
        }
        Ok(values)
    }

    pub(crate) fn getValues(&mut self, read: &SAMRecord) -> HtsResult<&[(i32, i32)]> {
        let contig = read.getReferenceName();
        let left = read.getAlignmentStart();
        let right = read.getAlignmentEnd().map_err(sam_error)?;
        self.hits.clear();
        if contig == "*" || left < 1 || right < left {
            return Ok(&[]);
        }
        for src in &mut self.sources {
            if src.contig != contig || left < src.left || right > src.right {
                src.spans.clear();
                src.contig = contig.to_owned();
                src.left = left;
                src.right = right.saturating_add(self.lookahead);
                let mut maximum = 0;
                let mut add = |start: i32, end: i32| {
                    maximum = maximum.max(end);
                    src.spans.push((start, end, maximum));
                };
                match &mut src.reader{
                    Reader::Vcf(reader)=>{
                        for row in reader.query(contig,left,src.right).map_err(user)? {
                            let record=row.map_err(user)?;
                            add(record.getStart(),record.getEnd());
                        }
                    }
                    Reader::Bed(reader)=>{
                        for row in reader.query(contig,left,src.right).map_err(user)? {
                            let record=row.map_err(user)?;
                            add(record.getStart(),record.getEnd());
                        }
                    }
                    Reader::Unindexed(path)=>return Err(user(format!("Input {path} must support random access to enable queries by interval. If it's a file, please index it using the bundled tool IndexFeatureFile"))),
                }
            }
            let first = src.spans.partition_point(|s| s.2 < left);
            for &(start, end, _) in &src.spans[first..] {
                if start > right {
                    break;
                }
                if end >= left {
                    self.hits.push((start, end));
                }
            }
        }
        Ok(&self.hits)
    }
    pub(crate) fn close(self) -> HtsResult<()> {
        for source in self.sources {
            source.close()?;
        }
        Ok(())
    }

    pub(crate) fn closeCollection(self) -> HtsResult<()> {
        AutoCloseableCollection::new(self.sources).close(Source::close)
    }
}
