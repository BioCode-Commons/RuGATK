//! GetPileupSummaries.java, local indexed population-variant track.
#![allow(non_snake_case)]
use crate::{
    base_utils::simpleBaseToBaseIndex,
    failure::{Failure, HtsResult},
    feature_data_source_native::variant_track::FeatureDataSource,
    gatk_tool_native::sequences,
    locus_walker_native::{traverseCoveredLoci, LocusWalker, MAX_DEPTH_PER_SAMPLE_NAME},
    pileup_summary_native::{PileupSummary, PileupSummaryTableWriter},
    queryname_sam::exception,
    read_walker_native::{library, sam::withMappingQualityDefault, ReadsPathDataSource, ARGS},
    reference_context_native::ReferenceContext,
    required_interval_argument_collection::RequiredIntervalArgumentCollection,
    sequence_dictionary_utils::validateDictionaries,
    variant_walker::native::{report, user},
};
use ruhtsjdk::htsjdk::{
    io::{HtsPath, IOPath},
    samtools::{QueryInterval, SAMFileHeader},
    variant::{variantcontext::VariantContext, vcf::VCFReader},
};
use rupicard_barclay::argparser::command_line_argument_parser::{
    ArgumentSpec as Spec, CommandLineArgumentParser, ParsedArguments,
};
use rupicard_jdk::java::lang::{double, j_str::JStr};
use std::{ffi::OsStr, path::Path, process::ExitCode};

const MAX_SITE_AF_LONG_NAME: &str = "maximum-population-allele-frequency";
const MIN_SITE_AF_LONG_NAME: &str = "minimum-population-allele-frequency";
const DEFAULT_MINIMUM_MAPPING_QUALITY: i32 = 50;
const FILTERS: &[&str] = &[
    "MappingQualityReadFilter", "MappingQualityAvailableReadFilter",
    "MappingQualityNotZeroReadFilter", "MappedReadFilter", "PrimaryLineReadFilter",
    "NotDuplicateReadFilter", "PassesVendorQualityCheckReadFilter",
    "NonZeroReferenceLengthAlignmentReadFilter", "MateOnSameContigOrNoMappedMateReadFilter",
    "GoodCigarReadFilter", "WellformedReadFilter",
];

struct Frequencies {
    min: f64,
    max: f64,
    sawVariantsWithoutAlleleFrequency: bool,
    sawVariantsWithAlleleFrequency: bool,
    warn: bool,
}
impl Frequencies {
    fn alleleFrequencyInRange(&mut self, vc: &VariantContext) -> HtsResult<Option<f64>> {
        if !vc.hasAttribute("AF") {
            if !self.sawVariantsWithoutAlleleFrequency && self.warn {
                eprintln!("WARN  GetPileupSummaries - Variant context at {}:{} lacks allele frequency (AF) field.",
                    vc.getContig(), vc.getStart());
            }
            self.sawVariantsWithoutAlleleFrequency = true;
            return Ok(None);
        }
        self.sawVariantsWithAlleleFrequency = true;
        let af = vc.getCommonInfo().getAttributeAsDouble("AF", -1.0)
            .map_err(|e| exception(e.className(), e))?;
        Ok((self.min < af && af < self.max).then_some(af))
    }
}

struct GetPileupSummaries<'a> {
    loci: FeatureDataSource,
    af: Frequencies,
    outputTable: &'a str,
    writer: PileupSummaryTableWriter,
}

impl LocusWalker for GetPileupSummaries<'_> {
    type Pileup = [i32; 4];
    const INCLUDE_DELETIONS: bool = true;
    const CHECK_UNMAPPED: bool = true;
    const USE_QUALITIES: bool = false;

    fn emitEmptyLoci(&self) -> bool { false }

    fn addBase(&self, counts: &mut Self::Pileup, base: u8, _: i8) {
        let index = simpleBaseToBaseIndex(base);
        if index != -1 {
            let n = &mut counts[index as usize];
            *n = n.wrapping_add(1);
        }
    }

    fn apply(&mut self, contig: &str, pos: i32, _: u8, counts: &Self::Pileup) -> HtsResult<()> {
        let Some(vc) = self.loci.firstOverlapping(contig, pos)? else { return Ok(()); };
        if vc.isBiallelic() && vc.isSNP() {
            if let Some(af) = self.af.alleleFrequencyInRange(vc)? {
                let record = PileupSummary::fromVariantContext(vc, counts, af)?;
                self.writer.writeRecord(&record).map_err(|_| user(format!(
                    "Encountered an IO exception while writing to {}", self.outputTable)))?;
            }
        }
        Ok(())
    }
}

impl<'a> GetPileupSummaries<'a> {
    fn onTraversalStart(loci: FeatureDataSource, af: Frequencies, header: &SAMFileHeader,
                        output: &'a str) -> HtsResult<Self> {
        if loci.reader.getHeader().getInfoHeaderLine("AF").is_none() {
            return Err(user("Bad input: Population vcf does not have an allele frequency (AF) info field in its header."));
        }
        let path = Path::new(output);
        let createError = |_| {
            let absolute = std::path::absolute(path).unwrap_or_else(|_| path.to_owned());
            user(format!("Couldn't write file {} because exception {output}", absolute.display()))
        };
        let mut writer = PileupSummaryTableWriter::new(path).map_err(createError)?;
        let sample = header.getReadGroups().iter().filter_map(|rg| rg.getSample())
            .min_by(|a, b| a.encode_utf16().cmp(b.encode_utf16()))
            .ok_or_else(|| exception("java.util.NoSuchElementException", "No value present"))?;
        writer.writeMetadata(sample).map_err(createError)?;
        Ok(Self { loci, af, outputTable: output, writer })
    }

    fn onTraversalSuccess(&self) -> HtsResult<()> {
        if self.af.sawVariantsWithoutAlleleFrequency && !self.af.sawVariantsWithAlleleFrequency {
            return Err(user("Bad input: No variants in population vcf had an allele frequency (AF) field."));
        }
        Ok(())
    }

    fn closeTool(mut self) -> HtsResult<()> {
        self.writer.close().map_err(|_| user(format!(
            "Encountered an IO exception while closing {}", self.outputTable)))?;
        self.loci.reader.close().map_err(user)
    }
}

fn run(args: &ParsedArguments<'_>) -> HtsResult<()> {
    let af = |key: &str, default| match args.get(key) {
        Some(s) => double::parseDouble(&JStr::from(s)).map_err(|_| Failure(1, format!(
            "Argument {key} has a bad value: {s}. Failure constructing 'Double' from the string '{s}'."))),
        None => Ok(default),
    };
    let af = Frequencies {
        min: af(MIN_SITE_AF_LONG_NAME, 0.01)?,
        max: af(MAX_SITE_AF_LONG_NAME, 0.2)?,
        sawVariantsWithoutAlleleFrequency: false,
        sawVariantsWithAlleleFrequency: false,
        warn: !matches!(args.get("verbosity"), Some("ERROR" | "OFF")),
    };
    let depth = crate::copy_number_argument_validation_utils::integer(args, MAX_DEPTH_PER_SAMPLE_NAME, 0)?;
    if depth > 0 {
        return Err(Failure(69, "LocusWalker downsampling is not available.".into()));
    }
    let mut filters = withMappingQualityDefault(args, FILTERS, DEFAULT_MINIMUM_MAPPING_QUALITY)?;
    if args.values("disable-read-filter").iter().any(|n| n == "MappingQualityReadFilter") {
        // GATK's plugin descriptor sees the tool's default quality as a
        // supplied dependent argument before --verbosity is applied.
        crate::read_walker_native::filter_options::native::warning(
            "Values were supplied for (MappingQualityReadFilter) that is also disabled");
    }
    let reference = args.get("reference").map(HtsPath::new).transpose().map_err(user)?;
    let refPath = reference.as_ref().map(IOPath::toPath).transpose().map_err(user)?;
    let reference = refPath.map(ReferenceContext::new).transpose()?;
    let mut source = ReadsPathDataSource::new(args, refPath)?;
    if args.get("read-validation-stringency") == Some("STRICT") {
        source.prepare_packed_bam_queries();
    }
    let header = source.getHeader();
    let dict = header.getSequenceDictionary();
    let variants = FeatureDataSource::new(args.get("variant").unwrap(),
        args.tags("variant").first().and_then(Option::as_deref))?;
    let master = match &reference {
        Some(r) => r.getSequenceDictionary()?,
        None => dict,
    };
    let intervals = RequiredIntervalArgumentCollection::new(args).getIntervals(args, master)?;
    if args.get("disable-sequence-dictionary-validation") != Some("true") {
        let reads = sequences(dict)?;
        if reference.is_some() {
            validateDictionaries("reference", &sequences(master)?, "reads", &reads, source.has_cram)?;
        }
        if let Some(featureDict) = variants.reader.getHeader().getSequenceDictionary().map_err(user)? {
            let features = sequences(&featureDict)?;
            if reference.is_some() {
                validateDictionaries("reference", &sequences(master)?, "features", &features, false)?;
            }
            validateDictionaries("reads", &reads, "features", &features, false)?;
        }
    }
    let unmapped = args.values("intervals").iter().any(|s| s.eq_ignore_ascii_case("unmapped"));
    let mut regions = intervals.iter().map(|v| {
        QueryInterval::new(dict.getSequenceIndex(v.getContig()), v.getStart(), v.getEnd()).map_err(user)
    }).collect::<HtsResult<Vec<_>>>()?;
    let regions = QueryInterval::optimizeIntervals(&mut regions);
    source.setTraversalBounds(&regions, unmapped)?;
    let mut tool = GetPileupSummaries::onTraversalStart(variants, af, header, args.get("output").unwrap())?;
    let result = if depth < 0 {
        Err(Failure(1, format!("Argument max-depth-per-sample has a bad value: {depth}. should be a positive number")))
    } else {
        traverseCoveredLoci(&mut tool, &mut source, &intervals, &regions, unmapped, &mut filters)
            .and_then(|_| tool.onTraversalSuccess())
    };
    let closed = tool.closeTool();
    if let Some(r) = reference { r.close()?; }
    result.and(closed)?;
    println!("Tool returned:\nSUCCESS");
    Ok(())
}

fn instanceMain(argv: &[impl AsRef<OsStr>]) -> HtsResult<()> {
    let raw = argv.iter().map(|s| {
        s.as_ref().to_str().map(str::to_owned).ok_or("Invalid UTF-8 argument")
    }).collect::<Result<Vec<_>, _>>()?;
    let mut specs = vec![
        Spec::new("output", "O", false, false).required(),
        Spec::new("variant", "V", false, false).required().taggable(),
        Spec::new(MIN_SITE_AF_LONG_NAME, "min-af", false, false),
        Spec::new(MAX_SITE_AF_LONG_NAME, "max-af", false, false),
        Spec::new(MAX_DEPTH_PER_SAMPLE_NAME, "", false, false),
        RequiredIntervalArgumentCollection::INTERVALS,
    ];
    specs.extend(ARGS.iter().filter(|s| !matches!(s.name, "output" | "intervals")).copied());
    specs.extend(library::ARGUMENTS.iter().map(|(spec, _)| *spec));
    let parsed = CommandLineArgumentParser::new(&specs).parseArguments(&raw)
        .map_err(|e| Failure(1, e.message))?;
    run(&parsed)
}

pub fn run_os(args: &[impl AsRef<OsStr>]) -> ExitCode {
    report(instanceMain(args))
}
