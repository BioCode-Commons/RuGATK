//! ASEReadCounter.java. Count alleles only at heterozygous biallelic
//! features. Fragment selection precedes the deletion and quality filters.
#![allow(non_snake_case)]
use crate::{
    copy_number_argument_validation_utils::integer,
    failure::{Failure, HtsResult},
    feature_data_source_native::variant_track::FeatureDataSource,
    gatk_tool_native::sequences,
    locus_walker_context::{LocusWalkerContext, PileupElement},
    locus_walker_contexts::LocusWalker,
    queryname_sam::exception,
    read_pileup_native::getOverlappingFragmentFilteredPileup,
    sequence_dictionary_utils::validateDictionaries,
    variant_walker::native::user,
};
use ruhtsjdk::htsjdk::samtools::{SAMFileHeader, SAMSequenceDictionary};
use rupicard_barclay::argparser::command_line_argument_parser::{
    ArgumentSpec as Spec, ParsedArguments,
};
use rupicard_jdk::java::lang::{integer::parseInt, j_str::JStr};
use std::{
    ffi::OsStr, fs::File, io::{self, BufWriter, Write}, path::Path, process::ExitCode,
};

#[allow(non_camel_case_types)]
#[derive(PartialEq, Eq, Clone, Copy)]
enum CountPileupType {
    COUNT_READS,
    COUNT_FRAGMENTS,
    COUNT_FRAGMENTS_REQUIRE_SAME_BASE,
}

struct ASEReadCounter {
    variants: Vec<FeatureDataSource>,
    outputStream: BufWriter<Box<dyn Write>>,
    separator: char,
    countType: CountPileupType,
    minMappingQuality: i32,
    minBaseQuality: i8,
    minDepthOfNonFilteredBases: i32,
    warn: bool,
}

fn warning(message: impl std::fmt::Display) {
    let date = rupicard_jdk::java::util::date::now_string();
    let time = date.split_ascii_whitespace().nth(3).unwrap_or_default();
    let ms = std::time::SystemTime::now().duration_since(std::time::UNIX_EPOCH)
        .unwrap_or_default().subsec_millis();
    eprintln!("{time}.{ms:03} WARN  ASEReadCounter - {message}");
}

fn badEnum(name: &str, value: &str, ty: &str, values: &str) -> Failure {
    Failure(1, format!("Argument {name} has a bad value: {value}. '{value}' is not a valid value for {ty}. Allowed values are Possible values: {{{values}}} "))
}

fn createOutput(path: &str) -> HtsResult<File> {
    File::create(path).map_err(|e| {
        let absolute = std::env::current_dir().unwrap_or_default().join(Path::new(path));
        let message = e.to_string();
        let reason = message.split(" (os error ").next().unwrap_or(&message);
        user(format!("Couldn't write file {} because exception {path} ({reason})", absolute.display()))
    })
}

impl LocusWalker for ASEReadCounter {
    const REQUIRES_OUTPUT: bool = false;
    const NEEDS_READ_GROUPS: bool = true;
    const REJECT_UNMAPPED: bool = true;
    const USE_PILEUP_CACHE: bool = true;
    const ARGUMENTS: &'static [Spec<'static>] = &[
        Spec::new("variant", "V", false, true).required().taggable(),
        Spec::new("min-depth-of-non-filtered-base", "min-depth", false, false),
        Spec::new("min-mapping-quality", "mmq", false, false),
        Spec::new("min-base-quality", "mbq", false, false),
        Spec::new("count-overlap-reads-handling", "overlap", false, false),
        Spec::new("output-format", "", false, false),
    ];

    fn getDefaultReadFilters() -> &'static [&'static str] {
        &["ValidAlignmentStartReadFilter", "ValidAlignmentEndReadFilter",
          "HasReadGroupReadFilter", "MatchingBasesAndQualsReadFilter",
          "SeqIsStoredReadFilter", "NotDuplicateReadFilter",
          "NotSecondaryAlignmentReadFilter", "MappedReadFilter"]
    }

    fn needsReadNames(args: &ParsedArguments) -> bool {
        args.get("count-overlap-reads-handling") != Some("COUNT_READS")
    }

    fn onTraversalStart(
        args: &ParsedArguments, header: &SAMFileHeader, dictionary: &SAMSequenceDictionary,
    ) -> HtsResult<Self> {
        let minDepthOfNonFilteredBases = integer(args, "min-depth-of-non-filtered-base", -1)?;
        let minMappingQuality = integer(args, "min-mapping-quality", 0)?;
        let raw = args.get("min-base-quality").unwrap_or("0");
        let minBaseQuality = parseInt(&JStr::from(raw)).ok()
            .and_then(|v| i8::try_from(v).ok()).ok_or_else(|| Failure(1, format!(
                "Argument min-base-quality has a bad value: {raw}. Failure constructing 'Byte' from the string '{raw}'."
            )))?;
        let countType = match args.get("count-overlap-reads-handling") {
            None | Some("COUNT_FRAGMENTS_REQUIRE_SAME_BASE") => CountPileupType::COUNT_FRAGMENTS_REQUIRE_SAME_BASE,
            Some("COUNT_READS") => CountPileupType::COUNT_READS,
            Some("COUNT_FRAGMENTS") => CountPileupType::COUNT_FRAGMENTS,
            Some(v) => return Err(badEnum("count-overlap-reads-handling", v, "CountPileupType",
                "COUNT_READS, COUNT_FRAGMENTS, COUNT_FRAGMENTS_REQUIRE_SAME_BASE")),
        };
        let separator = match args.get("output-format") {
            None | Some("RTABLE" | "TABLE") => '\t',
            Some("CSV") => ',',
            Some(v) => return Err(badEnum("output-format", v, "OUTPUT_FORMAT", "TABLE, RTABLE, CSV")),
        };
        let mut variants = Vec::new();
        for (path, tag) in args.values("variant").iter().zip(args.tags("variant")) {
            let track = FeatureDataSource::new(path, tag.as_deref())?;
            if args.get("disable-sequence-dictionary-validation") != Some("true") {
                if let Some(features) = track.reader.getFileHeader().getSequenceDictionary().map_err(user)? {
                    let features = sequences(&features)?;
                    if args.has("reference") {
                        validateDictionaries("reference", &sequences(dictionary)?, "features", &features, false)?;
                    }
                    validateDictionaries("reads", &sequences(header.getSequenceDictionary())?, "features", &features, false)?;
                }
            }
            variants.push(track);
        }
        let output: Box<dyn Write> = match args.get("output") {
            Some(path) => Box::new(createOutput(path)?),
            None => Box::new(io::stdout()),
        };
        let mut outputStream = BufWriter::new(output);
        let s = separator;
        writeln!(outputStream, "contig{s}position{s}variantID{s}refAllele{s}altAllele{s}refCount{s}altCount{s}totalCount{s}lowMAPQDepth{s}lowBaseQDepth{s}rawDepth{s}otherBases{s}improperPairs").map_err(user)?;
        let warn = args.get("verbosity") != Some("ERROR");
        if warn {
            for (i, track) in variants.iter().enumerate() {
                if track.reader.getFileHeader().getGenotypeSamples().is_empty() {
                    let name = args.tags("variant")[i].as_deref().unwrap_or(&args.values("variant")[i]);
                    let edge = "#".repeat(101);
                    warning(format!("\n{edge}\nVariant input file {name} lacks genotype fields. Variants from this file will produce no results in the output.\n{edge}"));
                }
            }
        }
        Ok(Self { variants, outputStream, separator, countType,
            minMappingQuality, minBaseQuality, minDepthOfNonFilteredBases, warn })
    }

    fn apply(&mut self, context: LocusWalkerContext) -> HtsResult<()> {
        let contig = context.contig;
        let position = context.start;
        let refAllele = context.getReferenceContext().ok_or_else(|| exception(
            "java.lang.ArrayIndexOutOfBoundsException", "Index 0 out of bounds for length 0"
        ))?;
        let mut variant = None;
        for track in &mut self.variants {
            for vc in track.getValues(contig, position, position, 1000)? {
                if variant.replace(vc).is_some() {
                    return Err(user(format!("More then one variant context at position: {contig}:{position}")));
                }
            }
        }
        let Some(vc) = variant else { return Ok(()); };
        if !vc.isBiallelic() {
            if self.warn {
                warning(format!("Ignoring site: cannot run ASE on non-biallelic sites: {}", vc.toString().map_err(user)?));
            }
            return Ok(());
        }
        if vc.getHetCount().map_err(user)? < 1 {
            if self.warn {
                warning(format!("Ignoring site: variant is not het at postion: {contig}:{position}"));
            }
            return Ok(());
        }
        let altAllele = *vc.getAlternateAllele(0).map_err(user)?.getBases().first().ok_or_else(||
            user("The file of variant sites must contain heterozygous sites and cannot be a GVCF file containing <NON_REF> alleles."))?;
        let pileup = context.getAlignmentContext();
        let mut counts = SiteCounts::default();
        let mut count = |p: &PileupElement| -> HtsResult<()> {
            if p.deletion { return Ok(()); }
            counts.rawDepth += 1;
            if p.read.as_ref().ok_or("Missing pileup read")?.improperPair {
                counts.improperPairs += 1;
            } else if i32::from(p.mappingQuality) < self.minMappingQuality {
                counts.lowMAPQDepth += 1;
            } else if (p.quality as i8) < self.minBaseQuality {
                counts.lowBaseQDepth += 1;
            } else if p.base == refAllele {
                counts.refCount += 1;
            } else if p.base == altAllele {
                counts.altCount += 1;
            } else {
                counts.otherBases += 1;
            }
            Ok(())
        };
        filterPileup(pileup, self.countType, &mut count)?;
        if counts.refCount + counts.altCount >= self.minDepthOfNonFilteredBases {
            counts.calculateLineForSite(&mut self.outputStream, self.separator,
                &context, vc.getID(), refAllele, altAllele)?;
        }
        Ok(())
    }

    fn closeTool(mut self) -> HtsResult<()> {
        self.outputStream.flush().map_err(user)
    }
}

fn filterPileup(
    originalPileup: &[PileupElement], countType: CountPileupType,
    count: &mut impl FnMut(&PileupElement) -> HtsResult<()>,
) -> HtsResult<()> {
    if countType == CountPileupType::COUNT_READS {
        originalPileup.iter().try_for_each(count)
    } else {
        let discard = countType == CountPileupType::COUNT_FRAGMENTS_REQUIRE_SAME_BASE;
        getOverlappingFragmentFilteredPileup(originalPileup, discard)?.try_for_each(count)
    }
}

#[derive(Default)]
struct SiteCounts {
    refCount: i32,
    altCount: i32,
    lowMAPQDepth: i32,
    lowBaseQDepth: i32,
    rawDepth: i32,
    otherBases: i32,
    improperPairs: i32,
}

impl SiteCounts {
    fn calculateLineForSite(
        &self, output: &mut impl Write, s: char, context: &LocusWalkerContext,
        siteID: &str, refAllele: u8, altAllele: u8,
    ) -> HtsResult<()> {
        writeln!(output, "{}{s}{}{s}{siteID}{s}{}{s}{}{s}{}{s}{}{s}{}{s}{}{s}{}{s}{}{s}{}{s}{}",
            context.contig, context.start, char::from(refAllele), char::from(altAllele),
            self.refCount, self.altCount, self.refCount + self.altCount,
            self.lowMAPQDepth, self.lowBaseQDepth, self.rawDepth,
            self.otherBases, self.improperPairs).map_err(user)
    }
}

pub fn run_os(args: &[impl AsRef<OsStr>]) -> ExitCode {
    ASEReadCounter::run_os(args)
}
