//! FeatureDataSource.getGenomicsDBFeatureReader for local gendb inputs.
#![allow(non_snake_case)]
use crate::{
    failure::{Failure, HtsResult},
    genomicsdb_export::GenomicsDBFeatureReader,
    genomicsdb_options::GenomicsDBOptions,
};
use std::{io, path::Path};

pub(crate) fn getGenomicsDBFeatureReader(
    workspace: &Path,
    options: GenomicsDBOptions<'_>,
) -> HtsResult<GenomicsDBFeatureReader> {
    if matches!(workspace.try_exists(), Ok(false)) {
        return Err(Failure(
            2,
            format!(
                "GenomicsDB workspace drivingVariantFile:gendb://{} does not exist",
                workspace.display()
            ),
        ));
    }
    GenomicsDBFeatureReader::new(workspace, options).map_err(|e| {
        if e.kind() == io::ErrorKind::Unsupported {
            Failure(69, e.to_string())
        } else {
            Failure(2, "Couldn't create GenomicsDBFeatureReader".to_owned())
        }
    })
}

/// Indexed variant track for monotonically increasing single-locus queries.
/// Keep the original query span and first overlapping record in file order.
#[cfg(feature = "jvm-free")]
pub(crate) mod variant_track {
    use super::*;
    use crate::{required_interval_argument_collection::checkIndex, variant_walker::native::user};
    use ruhtsjdk::htsjdk::{
        io::{HtsPath, IOPath},
        samtools::SAMSequenceDictionary,
        variant::{variantcontext::VariantContext, vcf::{VCFFileReader, VCFReader}},
    };
    use std::collections::VecDeque;

    pub(crate) struct FeatureDataSource {
        pub(crate) reader: VCFFileReader,
        cache: VecDeque<VariantContext>,
        contig: String,
        start: i32,
        end: i32,
        input: HtsPath,
        indexed: bool,
    }

    /// Both the driving VCF and auxiliary tracks must reject an unindexed
    /// block-compressed file before interval processing starts.
    pub(crate) fn openVariantFile(
        raw: &str, tag: Option<&str>,
    ) -> HtsResult<(HtsPath, VCFFileReader, bool)> {
        let spec = HtsPath::new(raw).map_err(user)?;
        let path = spec.toPath().map_err(user)?;
        if !path.try_exists().map_err(user)? {
            return Err(user(format!("Couldn't read file {}. Error was: It doesn't exist.", spec.getURIString())));
        }
        let mut reader = VCFFileReader::withRequirement(path, false).map_err(user)?;
        let indexed = reader.isQueryable().map_err(user)?;
        checkIndex(raw, tag, indexed)?;
        Ok((spec, reader, indexed))
    }

    /// Header contigs take precedence. Look in the index only on a header
    /// miss, without modifying VCF metadata or reopening the variant file.
    pub(crate) fn dictionaryForVariants(
        header: Option<SAMSequenceDictionary>, indexed: Option<&HtsPath>,
    ) -> HtsResult<Option<SAMSequenceDictionary>> {
        if header.as_ref().is_some_and(|d| !d.isEmpty()) {
            return Ok(header);
        }
        #[cfg(not(feature = "htsjdk-jni"))]
        if let Some(spec) = indexed {
            return crate::index_utils_native::createSequenceDictionaryFromFeatureIndex(
                spec.toPath().map_err(user)?, spec.getURIString(),
            );
        }
        Ok(None)
    }

    impl FeatureDataSource {
        const DEFAULT_QUERY_LOOKAHEAD_BASES: i32 = 1000;

        pub(crate) fn new(raw: &str, tag: Option<&str>) -> HtsResult<Self> {
            let (input, reader, indexed) = openVariantFile(raw, tag)?;
            Ok(Self { reader, cache: VecDeque::new(), contig: String::new(), start: 0, end: 0,
                input, indexed })
        }

        pub(crate) fn getSequenceDictionary(&self) -> HtsResult<Option<SAMSequenceDictionary>> {
            dictionaryForVariants(
                self.reader.getFileHeader().getSequenceDictionary().map_err(user)?,
                self.indexed.then_some(&self.input),
            )
        }

        pub(crate) fn firstOverlapping(&mut self, contig: &str, pos: i32) -> HtsResult<Option<&VariantContext>> {
            self.seek(contig, pos, pos, Self::DEFAULT_QUERY_LOOKAHEAD_BASES)?;
            Ok(self.cache.front().filter(|v| v.getStart() <= pos))
        }

        pub(crate) fn getValues(&mut self, contig: &str, pos: i32, stop: i32, queryLookaheadBases: i32)
            -> HtsResult<impl Iterator<Item = &VariantContext>>
        {
            self.seek(contig, pos, stop, queryLookaheadBases)?;
            Ok(self.cache.iter().take_while(move |v| v.getStart() <= stop)
                .filter(move |v| v.getEnd() >= pos))
        }

        fn seek(&mut self, contig: &str, pos: i32, stop: i32, queryLookaheadBases: i32) -> HtsResult<()> {
            if !self.indexed {
                return Err(user(format!("Input {} must support random access to enable queries by interval. If it's a file, please index it using the bundled tool IndexFeatureFile", self.input.getRawInputString())));
            }
            if self.contig != contig || self.start > pos || self.end < stop {
                self.cache.clear();
                self.contig.clear();
                self.contig.push_str(contig);
                self.end = stop.checked_add(queryLookaheadBases)
                    .ok_or_else(|| crate::queryname_sam::exception("java.lang.ArithmeticException", "integer overflow"))?;
                let mut iter = self.reader.query(contig, pos, self.end).map_err(user)?;
                for record in iter.by_ref() {
                    self.cache.push_back(record.map_err(user)?);
                }
                iter.close();
            }
            while self.cache.front().is_some_and(|v| v.getEnd() < pos) {
                self.cache.pop_front();
            }
            self.start = pos;
            Ok(())
        }
    }
}

/// BED features are queried in the same one-based closed intervals as
/// variants. Keep only the bounds after decoding through the BED codec.
#[cfg(feature = "jvm-free")]
pub(crate) mod bed_track {
    use crate::{
        failure::HtsResult, gatk_tool_native::sequences,
        index_utils_native::createSequenceDictionaryFromFeatureIndex,
        required_interval_argument_collection::checkIndex,
        sequence_dictionary_utils::validateDictionaries,
        variant_walker::native::user,
    };
    use ruhtsjdk::htsjdk::{
        io::{HtsPath, IOPath},
        samtools::{util::Locatable, SAMSequenceDictionary},
        tribble::{bed::{BEDCodec, FullBEDFeature}, AbstractFeatureReader, FeatureReader},
    };
    use std::collections::VecDeque;

    pub(crate) struct FeatureDataSource {
        reader: Box<dyn FeatureReader<Record = FullBEDFeature, Header = ()>>,
        name: String,
        indexed: bool,
        contig: String,
        start: i32,
        end: i32,
        cache: VecDeque<(i32, i32)>,
    }

    impl FeatureDataSource {
        pub(crate) fn new(raw: &str, tag: Option<&str>) -> HtsResult<Self> {
            let spec = HtsPath::new(raw).map_err(user)?;
            if !spec.toPath().map_err(user)?.try_exists().map_err(user)? {
                return Err(user(format!("Couldn't read file {}. Error was: It doesn't exist.",
                    spec.getURIString())));
            }
            let mut reader = AbstractFeatureReader::getFeatureReaderWithRequirement(
                raw, BEDCodec::new(), false,
            ).map_err(user)?;
            let indexed = reader.hasIndex().map_err(user)?;
            checkIndex(raw, tag, indexed)?;
            Ok(Self { reader, indexed, name: raw.to_owned(), contig: String::new(),
                start: 0, end: 0, cache: VecDeque::new() })
        }

        pub(crate) fn validate(&self, dictionary: Option<&SAMSequenceDictionary>) -> HtsResult<()> {
            if !self.indexed { return Ok(()); }
            let spec = HtsPath::new(&self.name).map_err(user)?;
            let indexed = createSequenceDictionaryFromFeatureIndex(
                spec.toPath().map_err(user)?, spec.getURIString(),
            )?;
            if let (Some(best), Some(track)) = (dictionary, indexed) {
                validateDictionaries("best available", &sequences(best)?, "features",
                    &sequences(&track)?, false)?;
            }
            Ok(())
        }

        pub(crate) fn hasValues(
            &mut self, contig: &str, start: i32, end: i32, lookahead: i32,
        ) -> HtsResult<bool> {
            if !self.indexed {
                return Err(user(format!("Input {} must support random access to enable queries by interval. If it's a file, please index it using the bundled tool IndexFeatureFile", self.name)));
            }
            if self.contig != contig || start < self.start || end > self.end {
                self.cache.clear();
                self.contig.clear();
                self.contig.push_str(contig);
                self.end = end.checked_add(lookahead).ok_or_else(||
                    crate::queryname_sam::exception("java.lang.ArithmeticException", "integer overflow"))?;
                let mut iter = self.reader.query(contig, start, self.end).map_err(user)?;
                for feature in iter.by_ref() {
                    let f = feature.map_err(user)?;
                    self.cache.push_back((f.getStart(), f.getEnd()));
                }
                iter.close();
            }
            self.start = start;
            while self.cache.front().is_some_and(|&(_, stop)| stop < start) {
                self.cache.pop_front();
            }
            Ok(self.cache.front().is_some_and(|&(pos, _)| pos <= end))
        }

        pub(crate) fn close(&mut self) -> HtsResult<()> {
            self.reader.close().map_err(user)
        }
    }
}
