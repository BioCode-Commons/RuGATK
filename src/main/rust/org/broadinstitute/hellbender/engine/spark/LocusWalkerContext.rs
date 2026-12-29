//! Streaming local LocusWalker and LocusWalkerSpark contexts. Preserve the input
//! order inside each sample and the JDK sample-set order at each locus.
#![allow(non_snake_case)]
use crate::variant_walker::native::user;
use crate::{
    failure::{Failure, HtsResult},
    reference_context_native::ReferenceContext,
};
use ruhtsjdk::htsjdk::samtools::util::IOUtil;
use ruhtsjdk::htsjdk::{
    io::{HtsPath, IOPath},
    samtools::util::Locatable,
    tribble::{
        bed::{BEDCodec, FullBEDFeature},
        AbstractFeatureReader, FeatureReader,
    },
    variant::{
        variantcontext::VariantContext,
        vcf::{VCFFileReader, VCFReader},
    },
};
use std::rc::Rc;

pub(crate) struct ReadDetails {
    pub(crate) group: Option<usize>,
    pub(crate) activity: Option<Box<crate::locus_read_native::LocusRead<'static, ()>>>,
    pub(crate) name: String,
    pub(crate) start: i32,
    pub(crate) canOverlapMate: bool,
    pub(crate) improperPair: bool,
    lastIncluded: Option<Rc<std::cell::Cell<i32>>>,
    pub(crate) length: usize,
    pub(crate) mappingQuality: i32,
}

#[derive(Clone)]
pub(crate) struct PileupElement {
    pub(crate) mappingQuality: u8,
    pub(crate) sample: usize,
    pub(crate) base: u8,
    pub(crate) quality: u8,
    pub(crate) deletion: bool,
    pub(crate) reverse: bool,
    pub(crate) offset: i32,
    pub(crate) fragmentLength: i32,
    pub(crate) read: Option<Rc<ReadDetails>>,
}

pub(crate) struct LocusWalkerContext<'a> {
    pub(crate) contig: &'a str,
    pub(crate) start: i32,
    reference: Option<u8>,
    referenceReader: Option<&'a mut ReferenceContext>,
    elements: &'a [PileupElement],
}

impl LocusWalkerContext<'_> {
    pub(crate) fn empty(contig: &str, start: i32, reference: Option<u8>) -> LocusWalkerContext<'_> {
        LocusWalkerContext { contig, start, reference, referenceReader: None, elements: &[] }
    }
    pub(crate) fn getAlignmentContext(&self) -> &[PileupElement] {
        self.elements
    }
    pub(crate) fn getReferenceContext(&self) -> Option<u8> {
        self.reference
    }
    pub(crate) fn getReferenceBases(
        &mut self, leading: i32, trailing: i32,
    ) -> HtsResult<std::borrow::Cow<'_, [u8]>> {
        self.referenceReader.as_deref_mut().ok_or("Missing reference")?.getBases(
            self.contig, (self.start - leading).max(1), self.start.saturating_add(trailing),
        )
    }
    pub(crate) fn getFeatureContext(
        &self,
        inputs: &mut [FeatureInput],
        values: &mut String,
    ) -> HtsResult<()> {
        for input in inputs {
            input.getValues(self, values)?;
        }
        Ok(())
    }
}

enum Reader {
    Variants(VCFFileReader),
    Bed(Box<dyn FeatureReader<Record = FullBEDFeature, Header = ()>>),
}

enum Feature {
    Variant(VariantContext),
    Text(String),
}

struct Record {
    start: i32,
    end: i32,
    value: Feature,
}

impl Record {
    fn text(&mut self) -> HtsResult<&str> {
        // Avoid formatting long alleles or genotypes once per covered base.
        if let Feature::Variant(variant) = &self.value {
            self.value = Feature::Text(variant.toString().map_err(user)?);
        }
        match &self.value {
            Feature::Text(text) => Ok(text),
            _ => unreachable!(),
        }
    }

    fn bed(feature: FullBEDFeature) -> Self {
        // FullBEDFeature inherits Object.toString. The identity belongs to
        // the decoded object, not the genomic coordinates. Reuse its label
        // throughout one query cache and never expose memory addresses.
        use std::sync::atomic::{AtomicU32, Ordering};
        static NEXT: AtomicU32 = AtomicU32::new(1);
        let id = NEXT.fetch_add(1, Ordering::Relaxed) & 0x7fff_ffff;
        Self {
            start: feature.getStart(),
            end: feature.getEnd(),
            value: Feature::Text(format!("htsjdk.tribble.bed.FullBEDFeature@{id:x}")),
        }
    }
}

// FeatureDataSource queries 1,000 additional bases per cache miss.
pub(crate) struct FeatureInput {
    path: String,
    reader: Option<Reader>,
    contig: String,
    end: i32,
    records: std::collections::VecDeque<Record>,
}

impl FeatureInput {
    pub(crate) fn new(raw: &str) -> HtsResult<Self> {
        Self::open(raw, true)
    }

    pub(crate) fn local(raw: &str) -> HtsResult<Self> {
        Self::open(raw, false)
    }

    fn open(raw: &str, broadcast: bool) -> HtsResult<Self> {
        let spec = HtsPath::new(raw).map_err(user)?;
        let path = spec.toPath().map_err(user)?;
        if !broadcast && !path.exists() {
            return Err(user(format!("Couldn't read file {}. Error was: It doesn't exist.", spec.getURI())));
        }
        let compressed = IOUtil::hasBlockCompressedExtensionPath(path);
        let reader = if raw.ends_with(".vcf")
            || compressed
                && path.file_stem().is_some_and(|name| {
                    std::path::Path::new(name)
                        .extension()
                        .is_some_and(|ext| ext.eq_ignore_ascii_case("vcf"))
                }) {
            let mut input = VCFFileReader::withRequirement(path, false).map_err(user)?;
            let hasIndex = input.isQueryable().map_err(user)?;
            if compressed && (!hasIndex || broadcast) {
                input.close().map_err(user)?;
                if !hasIndex {
                    return Err(user(format!("An index is required but was not found for file {raw}. Support for unindexed block-compressed files has been temporarily disabled. Try running IndexFeatureFile on the input.")));
                }
                // The upstream Tabix reader is serialized with a live
                // inflater. Do not report success where the original
                // local Spark job fails during feature broadcast.
                return Err(Failure(
                    3,
                    "com.esotericsoftware.kryo.KryoException: Unable to serialize the Tabix reader during feature broadcast".into(),
                ));
            }
            if hasIndex {
                Some(Reader::Variants(input))
            } else {
                input.close().map_err(user)?;
                None
            }
        } else if broadcast && raw.ends_with(".bed") && path.is_file() {
            let mut input =
                AbstractFeatureReader::getFeatureReaderWithRequirement(raw, BEDCodec::new(), false)
                    .map_err(user)?;
            if input.hasIndex().map_err(user)? {
                Some(Reader::Bed(input))
            } else {
                input.close().map_err(user)?;
                None
            }
        } else {
            return Err(Failure(
                69,
                if broadcast {
                    "PileupSpark metadata requires a local BED or VCF input."
                } else {
                    "Pileup metadata requires a local indexed VCF."
                }.into(),
            ));
        };
        Ok(Self {
            path: raw.to_owned(),
            reader,
            contig: String::new(),
            end: 0,
            records: Default::default(),
        })
    }

    fn getValues(&mut self, locus: &LocusWalkerContext, values: &mut String) -> HtsResult<()> {
        let Some(reader) = self.reader.as_mut() else {
            return Err(Failure(3,format!("org.broadinstitute.hellbender.exceptions.UserException: Input {} must support random access to enable queries by interval. If it's a file, please index it using the bundled tool IndexFeatureFile",self.path)));
        };
        if locus.contig != self.contig || locus.start > self.end {
            self.contig = locus.contig.to_owned();
            self.end = locus.start.saturating_add(1000);
            self.records.clear();
            match reader {
                Reader::Variants(reader) => {
                    for row in reader
                        .query(locus.contig, locus.start, self.end)
                        .map_err(user)?
                    {
                        let row = row.map_err(user)?;
                        self.records.push_back(Record {
                            start: row.getStart(),
                            end: row.getEnd(),
                            value: Feature::Variant(row),
                        });
                    }
                }
                Reader::Bed(reader) => {
                    for row in reader
                        .query(locus.contig, locus.start, self.end)
                        .map_err(user)?
                    {
                        self.records.push_back(Record::bed(row.map_err(user)?));
                    }
                }
            }
        }
        while self
            .records
            .front()
            .is_some_and(|row| row.end < locus.start)
        {
            self.records.pop_front();
        }
        for row in &mut self.records {
            if row.start > locus.start {
                break;
            }
            if row.end >= locus.start {
                values.push_str(if values.is_empty() {
                    "[Feature(s): "
                } else {
                    ", "
                });
                values.push_str(row.text()?);
            }
        }
        Ok(())
    }

    pub(crate) fn close(mut self) -> HtsResult<()> {
        match &mut self.reader {
            Some(Reader::Variants(reader)) => reader.close().map_err(user),
            Some(Reader::Bed(reader)) => reader.close().map_err(user),
            None => Ok(()),
        }
    }
}

// Retain the context iterator name used by both local and Spark walkers.
#[path = "../../utils/locusiterator/LocusIteratorByState.rs"]
mod by_state;
pub(crate) use by_state::LocusIteratorByState as ContextIterator;
