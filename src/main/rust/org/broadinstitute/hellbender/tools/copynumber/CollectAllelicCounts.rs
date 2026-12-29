//! CollectAllelicCounts.java — local, single-sample, unthinned pileups.
#![allow(non_snake_case)]
use crate::{
    allelic_count_collector_native::AllelicCountCollector,
    collect_read_counts::{getDefaultReadFilters, parseReadCountArguments},
    copy_number_argument_validation_utils::{integer, validateOutputFiles},
    failure::{Failure, HtsResult},
    gatk_tool_native::sequences,
    locus_walker_native::{traverse, LocusWalker, MAX_DEPTH_PER_SAMPLE_NAME},
    nucleotide::{Counter, Nucleotide},
    read_walker_native::{library, ReadsPathDataSource},
    reference_context_native::ReferenceContext,
    required_interval_argument_collection::RequiredIntervalArgumentCollection,
    sequence_dictionary_utils::validateDictionaries,
    simple_sample_locatable_metadata::SimpleSampleLocatableMetadata,
    simple_sample_metadata::SimpleSampleMetadata,
    variant_walker::native::{report, user},
};
use ruhtsjdk::htsjdk::{
    io::{HtsPath, IOPath},
    samtools::{QueryInterval, SAMFileHeader},
};
use rupicard_barclay::argparser::command_line_argument_parser::{
    ArgumentSpec as Spec, ParsedArguments,
};
use std::{ffi::OsStr, path::Path, process::ExitCode};

pub(crate) const DEFAULT_MINIMUM_BASE_QUALITY: i32 = 20;
pub const MINIMUM_BASE_QUALITY_LONG_NAME: &str = "minimum-base-quality";
pub(crate) const FIELDS: &[Spec<'static>] = &[
    Spec::new("output", "O", false, false).required(),
    Spec::new(MINIMUM_BASE_QUALITY_LONG_NAME, "", false, false),
    Spec::new(MAX_DEPTH_PER_SAMPLE_NAME, "", false, false),
    RequiredIntervalArgumentCollection::INTERVALS,
    Spec::new("input", "I", false, true).required().taggable(),
    Spec::new("reference", "R", false, false)
        .required()
        .taggable(),
    Spec::new("read-index", "read-index", false, true).taggable(),
    Spec::new("read-validation-stringency", "VS", false, false),
    Spec::new("disable-bam-index-caching", "DBIC", true, false),
    Spec::new("disable-sequence-dictionary-validation", "", true, false),
    Spec::new("exclude-intervals", "XL", false, true).suppress_file_expansion(),
    Spec::new("interval-set-rule", "isr", false, false),
    Spec::new("interval-merging-rule", "imr", false, false),
    Spec::new("interval-padding", "ip", false, false),
    Spec::new("interval-exclusion-padding", "ixp", false, false),
    Spec::new("read-filter", "RF", false, true),
    Spec::new("inverted-read-filter", "XRF", false, true),
    Spec::new("disable-read-filter", "DF", false, true),
    Spec::new("disable-tool-default-read-filters", "", true, false),
    Spec::new("minimum-mapping-quality", "", false, false),
    Spec::new("maximum-mapping-quality", "", false, false),
    Spec::new("tmp-dir", "", false, false),
    Spec::new("QUIET", "", true, false),
    Spec::new("verbosity", "", false, false),
];

pub(crate) struct CollectAllelicCounts {
    minimumBaseQuality: i32,
    allelicCountCollector: AllelicCountCollector,
}

impl CollectAllelicCounts {
    pub(crate) fn new(metadata: SimpleSampleLocatableMetadata, minimumBaseQuality: i32) -> Self {
        Self {
            minimumBaseQuality,
            allelicCountCollector: AllelicCountCollector::new(metadata),
        }
    }

    pub(crate) fn intoCollector(self) -> AllelicCountCollector {
        self.allelicCountCollector
    }

    fn onTraversalStart(
        header: &SAMFileHeader,
        output: &Path,
        minimumBaseQuality: i32,
    ) -> HtsResult<Self> {
        validateOutputFiles(&[output])?;
        let metadata = SimpleSampleLocatableMetadata::fromParts(
            SimpleSampleMetadata::fromHeader(header)?,
            header.getSequenceDictionary().clone(),
        );
        Ok(Self::new(metadata, minimumBaseQuality))
    }

    fn onTraversalSuccess(self, output: &Path) -> HtsResult<()> {
        self.allelicCountCollector.getAllelicCounts()?.write(output)
    }
}

impl LocusWalker for CollectAllelicCounts {
    type Pileup = Counter;
    fn emitEmptyLoci(&self) -> bool {
        true
    }
    fn addBase(&self, pileup: &mut Counter, base: u8, quality: i8) {
        AllelicCountCollector::addBase(pileup, base, quality, self.minimumBaseQuality)
    }
    fn apply(&mut self, contig: &str, pos: i32, refBase: u8, pileup: &Counter) -> HtsResult<()> {
        self.allelicCountCollector
            .collectAtLocus(Nucleotide::decode(refBase), pileup, contig, pos)
    }
}

fn run(args: &ParsedArguments, bounds: (i32, i32)) -> HtsResult<()> {
    let minimumBaseQuality = integer(
        args,
        MINIMUM_BASE_QUALITY_LONG_NAME,
        DEFAULT_MINIMUM_BASE_QUALITY,
    )?;
    if minimumBaseQuality < 0 {
        return Err(Failure(1,format!("Argument minimum-base-quality has a bad value: {minimumBaseQuality}. minimum allowed value 0")));
    }
    let depth = integer(args, MAX_DEPTH_PER_SAMPLE_NAME, 0)?;
    let output = Path::new(args.get("output").ok_or("Missing output")?);
    // The additional library filters and MappingQualityReadFilter(30)
    // coincide with CollectReadCounts after duplicate MAPPED is resolved.
    let mut filters = getDefaultReadFilters(args, bounds)?;
    let spec = HtsPath::new(args.get("reference").ok_or("Missing reference")?).map_err(user)?;
    let path = spec.toPath().map_err(user)?;
    let mut reference = ReferenceContext::new(path)?;
    let mut source = ReadsPathDataSource::new(args, Some(path))?;
    if args.get("read-validation-stringency") == Some("STRICT") {
        source.prepare_packed_bam_queries();
    }
    let header = source.getHeader();
    let dict = header.getSequenceDictionary();
    let master = reference.getSequenceDictionary()?;
    let intervals = RequiredIntervalArgumentCollection::new(args).getIntervals(args, master)?;
    if args.get("disable-sequence-dictionary-validation") != Some("true") {
        validateDictionaries(
            "reference",
            &sequences(master)?,
            "reads",
            &sequences(dict)?,
            source.has_cram,
        )?;
    }
    let unmapped = args
        .values("intervals")
        .iter()
        .any(|v| v.eq_ignore_ascii_case("unmapped"));
    let mut regions = intervals
        .iter()
        .map(|v| {
            QueryInterval::new(
                dict.getSequenceIndex(v.getContig()),
                v.getStart(),
                v.getEnd(),
            )
            .map_err(user)
        })
        .collect::<HtsResult<Vec<_>>>()?;
    let regions = QueryInterval::optimizeIntervals(&mut regions);
    source.setTraversalBounds(&regions, unmapped)?;
    let mut tool = CollectAllelicCounts::onTraversalStart(header, output, minimumBaseQuality)?;
    if depth < 0 {
        return Err(Failure(1,format!("Argument max-depth-per-sample has a bad value: {depth}. should be a positive number")));
    }
    if depth > 0 {
        return Err(Failure(
            69,
            "LocusWalker downsampling is not available.".into(),
        ));
    }
    traverse(
        &mut tool,
        &mut source,
        &mut reference,
        &intervals,
        &regions,
        unmapped,
        &mut filters,
    )?;
    reference.close()?;
    tool.onTraversalSuccess(output)
}

fn instanceMain(args: &[impl AsRef<OsStr>]) -> HtsResult<()> {
    let raw = args
        .iter()
        .map(|arg| {
            arg.as_ref()
                .to_str()
                .map(str::to_owned)
                .ok_or("Invalid UTF-8 argument")
        })
        .collect::<Result<Vec<_>, _>>()?;
    let mut specs = FIELDS.to_vec();
    specs.extend(library::ARGUMENTS.iter().map(|(spec, _)| *spec));
    let Some((parsed, bounds)) = parseReadCountArguments("CollectAllelicCounts", &specs, &raw)? else {
        return Ok(());
    };
    crate::command_line_program_native::checkTempDir(parsed.get("tmp-dir"))?;
    run(&parsed, bounds)
}

pub fn run_os(args: &[impl AsRef<OsStr>]) -> ExitCode {
    report(instanceMain(args))
}
