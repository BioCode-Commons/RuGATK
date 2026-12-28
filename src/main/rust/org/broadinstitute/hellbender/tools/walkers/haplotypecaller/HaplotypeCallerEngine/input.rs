//! Ordered HaplotypeCaller input filters. Shared predicates retain their
//! rejection counters across shards. Each shard owns its pre-transformer.
#![allow(non_snake_case)]
use crate::{
    failure::HtsResult,
    iupac_read_transformer_native::IUPACReadTransformer,
    read_walker_native::{read_filter::Element, sam::withMappingQualityDefault, Predicate},
};
use ruhtsjdk::htsjdk::samtools::{SAMRecord, SAMSequenceDictionary};
use rupicard_barclay::argparser::command_line_argument_parser::ParsedArguments;

pub const DEFAULT_READ_QUALITY_FILTER_THRESHOLD: i32 = 20;
pub fn makeStandardHCReadFilters() -> &'static [&'static str] {
    &[
        "MappingQualityReadFilter",
        "MappingQualityAvailableReadFilter",
        "MappedReadFilter",
        "NotSecondaryAlignmentReadFilter",
        "NotDuplicateReadFilter",
        "PassesVendorQualityCheckReadFilter",
        "NonZeroReferenceLengthAlignmentReadFilter",
        "GoodCigarReadFilter",
        "WellformedReadFilter",
    ]
}
pub fn makeStandardHCReadTransformer() -> IUPACReadTransformer {
    IUPACReadTransformer::new(true)
}

pub struct HCReadFilters<'a> {
    filters: Vec<Predicate<'a>>,
    dictionary: &'a SAMSequenceDictionary,
}
impl<'a> HCReadFilters<'a> {
    /// Standard HC arguments, without mode-specific overrides. DRAGEN mode
    /// also changes mapping quality *after* plugin resolution and must not
    /// be inferred merely from --minimum-mapping-quality.
    pub fn new(
        args: &'a ParsedArguments<'_>,
        dictionary: &'a SAMSequenceDictionary,
    ) -> HtsResult<Self> {
        let mut filters = withMappingQualityDefault(
            args,
            makeStandardHCReadFilters(),
            DEFAULT_READ_QUALITY_FILTER_THRESHOLD,
        )?;
        for filter in &mut filters {
            filter.setHeader()?;
        }
        Ok(Self {
            filters,
            dictionary,
        })
    }
    pub fn test(&mut self, read: &SAMRecord) -> HtsResult<bool> {
        for f in &mut self.filters {
            if !f.test(read, self.dictionary)? {
                return Ok(false);
            }
        }
        Ok(true)
    }
    /// The pre-transformer and the filters must see the original mapping
    /// quality. Only surviving records read XQ before positional downsampling.
    pub fn getTransformedReadStreamWithPostFilter<'r, I, F>(
        &'r mut self,
        reads: I,
        warn: F,
        transformDRAGENMapQ: bool,
    ) -> impl Iterator<Item = HtsResult<SAMRecord>> + 'r + use<'a, 'r, I, F>
    where
        I: IntoIterator<Item = HtsResult<SAMRecord>>,
        I::IntoIter: 'r,
        F: FnMut(&str) + 'r,
    {
        self.getTransformedReadStream(reads, warn).map(move |result| {
            let mut read = result?;
            if transformDRAGENMapQ {
                crate::dragen_mapping_quality_native::applyToRead(&mut read)?;
            }
            Ok(read)
        })
    }

    /// Transform before filtering, even for reads that will be rejected.
    /// The resulting stream precedes any optional post-filter transformer
    /// (identity for standard HC) and the positional downsampler.
    pub fn getTransformedReadStream<'r, I, F>(
        &'r mut self,
        reads: I,
        mut warn: F,
    ) -> impl Iterator<Item = HtsResult<SAMRecord>> + 'r + use<'a, 'r, I, F>
    where
        I: IntoIterator<Item = HtsResult<SAMRecord>>,
        I::IntoIter: 'r,
        F: FnMut(&str) + 'r,
    {
        let mut pre = makeStandardHCReadTransformer();
        reads.into_iter().filter_map(move |record| {
            let mut read = match record {
                Ok(read) => read,
                Err(e) => return Some(Err(e)),
            };
            match pre
                .apply(&mut read, &mut warn)
                .and_then(|()| self.test(&read))
            {
                Ok(true) => Some(Ok(read)),
                Ok(false) => None,
                Err(e) => Some(Err(e)),
            }
        })
    }
}
