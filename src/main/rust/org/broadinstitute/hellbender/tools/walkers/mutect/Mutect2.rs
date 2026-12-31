//! Mutect2 read selection and transformation before assembly. Assembly-region
//! traversal and somatic VCF output are owned by the caller.
#![allow(non_snake_case)]
use crate::{
    failure::HtsResult,
    m2_argument_collection::M2ArgumentCollection,
    mutect2_engine_native as engine,
    mutect_downsampler::MutectDownsampler,
    palindrome_artifact_clip_read_transformer::PalindromeArtifactClipReadTransformer,
    read_walker_native::{read_filter::Element, sam::withReadLengthDefault, Predicate},
};
use ruhtsjdk::htsjdk::samtools::{SAMRecord, SAMSequenceDictionary};
use rupicard_barclay::argparser::command_line_argument_parser::ParsedArguments;
use std::{borrow::Borrow, path::Path};

pub struct Mutect2<'m> {
    pub mtac: &'m M2ArgumentCollection,
    pub maxReadsPerAlignmentStart: i32,
    pub usePileupDetection: bool,
}

pub struct MutectReadFilter<'a> {
    filters: Vec<Predicate<'a>>,
    dictionary: &'a SAMSequenceDictionary,
}
impl MutectReadFilter<'_> {
    pub fn test(&mut self, read: &SAMRecord) -> HtsResult<bool> {
        for filter in &mut self.filters {
            if !filter.test(read, self.dictionary)? {
                return Ok(false);
            }
        }
        Ok(true)
    }
}

impl Mutect2<'_> {
    pub fn useVariantAnnotations(&self) -> bool {
        true
    }
    pub fn getDefaultReadFilters(&self) -> &'static [&'static str] {
        engine::makeStandardMutect2ReadFilters()
    }
    pub fn makeReadFilter<'a>(
        &self,
        args: &'a ParsedArguments<'_>,
        dictionary: &'a SAMSequenceDictionary,
    ) -> HtsResult<MutectReadFilter<'a>> {
        let (mq, length) = engine::readFilterDefaults();
        let mq=if matches!(self.mtac.flowMode, crate::m2_argument_collection::FlowMode::ADVANCED) {1} else {mq};
        let mut filters =
            withReadLengthDefault(args, self.getDefaultReadFilters(), mq, Some(length))?;
        for filter in &mut filters {
            filter.setHeader()?;
        }
        Ok(MutectReadFilter {
            filters,
            dictionary,
        })
    }

    /// Called after the shared walker post-filter transformer. None is the
    /// upstream identity transform and must not open the reference.
    pub fn makePostReadFilterTransformer(
        &self,
        path: impl AsRef<Path>,
    ) -> HtsResult<Option<PalindromeArtifactClipReadTransformer>> {
        engine::makeStandardMutect2PostFilterReadTransformer(path, !self.mtac.dontClipITRArtifacts)
    }
    pub fn getDefaultVariantAnnotationGroups(&self) -> &'static [&'static str] {
        engine::getStandardMutect2AnnotationGroups()
    }
    pub fn createDownsampler<R: Borrow<SAMRecord>>(&self) -> HtsResult<MutectDownsampler<R>> {
        MutectDownsampler::new(
            self.maxReadsPerAlignmentStart,
            self.mtac.maxSuspiciousReadsPerAlignmentStart,
            self.mtac.downsamplingStride,
        )
    }
    pub fn shouldTrackPileupsForAssemblyRegions(&self) -> bool {
        self.usePileupDetection
    }
}

#[path = "Mutect2/driver.rs"]
mod driver;
pub use driver::{traverse, Traversal, RegionContext};
#[path = "Mutect2/cli.rs"]
mod cli;
pub(crate) use cli::{run_cli_os,validate_args};
