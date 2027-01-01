//! Strict VCF and interval-complete GVCF validation over local feature readers.
#![allow(non_snake_case)]
use crate::{
    command_line_program_native::warnEnabled,
    failure::{Failure, HtsResult},
    feature_data_source_native::variant_track::FeatureDataSource,
    genome_loc::GenomeLoc,
    genome_loc_sorted_set::{coveredSize, subtractRegionsWithProgress},
    queryname_sam::exception,
    reference_context_native::ReferenceContext,
    simple_interval::SimpleInterval,
    update_vcf_sequence_dictionary_native::getMasterSequenceDictionary,
    variant_walker::native::{cursor, overlaps_previous, user},
    variant_walker_base_native::{
        enabled, internal, run_cli_with_usage, VariantWalkerBase, DEFAULT_DRIVING_VARIANTS_LOOKAHEAD_BASES,
    },
};
use ruhtsjdk::htsjdk::{
    io::{HtsPath, IOPath},
    samtools::{util::Locatable, SAMSequenceDictionary},
    variant::{
        variantcontext::{Allele, VariantContext, VariantContextError},
        vcf::{VCFCodec, VCFHeaderVersion, VCFStreamReader, VCFStreamRecord},
    },
};
use rupicard_barclay::argparser::command_line_argument_parser::{
    ArgumentSpec as Spec, ParsedArguments,
};
use std::{collections::HashSet, ffi::OsStr, process::ExitCode};

const CONCRETE_TYPES: [&str; 4] = ["REF", "IDS", "ALLELES", "CHR_COUNTS"];
const GVCF_VALIDATE: &str = "validate-GVCF";
const DO_NOT_VALIDATE_FILTERED_RECORDS: &str = "do-not-validate-filtered-records";
const OPTIONS: &[Spec<'static>] = &[
    crate::read_input_argument_collection::READ_VALIDATION_STRINGENCY,
    Spec::new("dbsnp", "D", false, false).taggable(),
    Spec::new("validation-type-to-exclude", "Xtype", false, true),
    Spec::new(DO_NOT_VALIDATE_FILTERED_RECORDS, DO_NOT_VALIDATE_FILTERED_RECORDS, true, false),
    Spec::new("warn-on-errors", "warn-on-errors", true, false),
    Spec::new(GVCF_VALIDATE, "gvcf", true, false),
    Spec::new("fail-gvcf-on-overlap", "no-overlaps", true, false),
    Spec::new("sequence-dictionary", "", false, false).taggable(),
];

fn warn(message: &str) {
    if warnEnabled() {
        eprintln!("WARN  ValidateVariants - {message}");
    }
}

fn throwOrWarn(warnOnError: bool, message: String) -> HtsResult<()> {
    if !warnOnError {
        return Err(user(message));
    }
    if warnEnabled() {
        warn(&format!("***** {message} *****"));
    }
    Ok(())
}

fn calculateValidationTypesToApply(
    excludeTypes: &[String],
    gvcf: bool,
    hasReference: bool,
) -> HtsResult<Vec<&'static str>> {
    let mut excluded: HashSet<_> = excludeTypes.iter().map(String::as_str).collect();
    if gvcf && !excluded.contains("ALLELES") {
        warn("GVCF format is currently incompatible with allele validation. Not validating Alleles.");
    }
    if excluded.len() != excludeTypes.len() {
        warn("found repeat redundant validation types listed using the --validation-type-to-exclude argument");
    }
    if gvcf {
        excluded.insert("ALLELES");
    }
    if excluded.is_empty() {
        return Ok(vec!["ALL"]);
    }
    if excluded.contains("ALL") {
        if excluded.len() > 1 {
            warn("found ALL in the --validation-type-to-exclude list together with other concrete type exclusions that are redundant");
        }
        return Ok(Vec::new());
    }
    let result: Vec<_> = CONCRETE_TYPES.into_iter().filter(|t| !excluded.contains(*t)).collect();
    if result.contains(&"REF") && !hasReference {
        return Err(user("Validation type REF was selected but no reference was provided.  A reference is specified with the -R command line argument."));
    }
    Ok(result)
}

fn applyValidationType(
    vc: &VariantContext,
    observed: Option<&Allele>,
    rsIDs: &HashSet<String>,
    kind: &str,
) -> Result<(), VariantContextError> {
    let reported = Some(vc.getReference());
    let ids = (!rsIDs.is_empty()).then_some(rsIDs);
    match kind {
        "ALL" => {
            if let Some(allele) = observed {
                if ids.is_some() {
                    return vc.extraStrictValidation(reported, allele, ids);
                }
                vc.validateReferenceBases(reported, allele)?;
            }
            vc.validateAlternateAlleles()?;
            vc.validateChromosomeCounts()?;
            if ids.is_some() {
                vc.validateRSIDs(ids)?;
            }
            Ok(())
        }
        "REF" => vc.validateReferenceBases(reported, observed.expect("validated reference")),
        "IDS" => vc.validateRSIDs(ids),
        "ALLELES" => vc.validateAlternateAlleles(),
        "CHR_COUNTS" => vc.validateChromosomeCounts(),
        _ => unreachable!("validated validation type"),
    }
}

struct GvcfCoverage {
    dictionary: SAMSequenceDictionary,
    genomeLocSortedSet: Vec<GenomeLoc>,
    previousStart: i32,
    previousIntervalIsReference: bool,
    firstOverlap: Option<SimpleInterval>,
}

impl GvcfCoverage {
    fn location(&self, contig: &str, start: i32, stop: i32) -> HtsResult<GenomeLoc> {
        let seq = self.dictionary.getSequence(contig).ok_or_else(|| user(format!(
            "Badly formed genome unclippedLoc: Contig {contig} given as location, but this contig isn't present in the Fasta sequence dictionary"
        )))?;
        Ok(GenomeLoc {
            index: seq.getSequenceIndex(), start, stop, length: seq.getSequenceLength(),
        })
    }

    fn addGVCFRecord(&mut self, vc: &VariantContext, warnOnError: bool) -> HtsResult<()> {
        let loc = self.location(vc.getContig(), vc.getStart(), vc.getEnd())?;
        let reference = vc.getAlternateAlleles() == [Allele::NON_REF_ALLELE];
        if self.previousStart > -1 && loc.start < self.previousStart &&
            self.genomeLocSortedSet.last().is_some_and(|v| v.index == loc.index) {
            throwOrWarn(warnOnError, format!(
                "In a GVCF all records must ordered. Record: {} covers a position previously traversed.",
                vc.toStringWithoutGenotypes()
            ))?;
        }
        self.addInterval(vc.getContig(), loc, reference)?;
        if !vc.hasAllele(&Allele::NON_REF_ALLELE) {
            throwOrWarn(warnOnError, format!(
                "In a GVCF all records must contain a <NON_REF> allele. Offending record: {}",
                vc.toStringWithoutGenotypes()
            ))?;
        }
        Ok(())
    }

    fn addInterval(&mut self, contig: &str, loc: GenomeLoc, reference: bool) -> HtsResult<()> {
        let mut merged = false;
        if let Some(previous) = self.genomeLocSortedSet.last_mut().filter(|v| v.index == loc.index) {
            if previous.overlapsP(loc) && (self.previousIntervalIsReference || reference) {
                let interval = SimpleInterval::new(Some(contig), loc.start, loc.stop)
                    .map_err(internal)?;
                if warnEnabled() {
                    warn(&format!("Current interval {interval} overlaps previous interval ending at {}", previous.stop));
                }
                // The Java field is re-assigned at every overlap despite its name.
                self.firstOverlap = Some(interval);
            }
            if i64::from(loc.start) <= i64::from(previous.stop) + 1 &&
                i64::from(previous.start) <= i64::from(loc.stop) + 1 {
                previous.stop = previous.stop.max(loc.stop);
                merged = true;
            }
        }
        if !merged {
            self.genomeLocSortedSet.push(loc);
        }
        self.previousStart = loc.start;
        self.previousIntervalIsReference = reference;
        Ok(())
    }

    fn onTraversalSuccess(&mut self, ranges: &[SimpleInterval], failOnOverlap: bool, warnOnError: bool) -> HtsResult<()> {
        let included = if ranges.is_empty() {
            self.dictionary.getSequences().iter().map(|s| GenomeLoc {
                index: s.getSequenceIndex(), start: 1, stop: s.getSequenceLength(),
                length: s.getSequenceLength(),
            }).collect()
        } else {
            ranges.iter().map(|r| self.location(r.getContig(), r.getStart(), r.getEnd()))
                .collect::<HtsResult<Vec<_>>>()?
        };
        // In warning mode a malformed file can revisit a contig or move backwards.
        let covered = &mut self.genomeLocSortedSet;
        if !covered.is_sorted() {
            covered.sort_unstable();
            let mut count = 0;
            for index in 0..covered.len() {
                let loc = covered[index];
                if count > 0 && covered[count-1].overlapsP(loc) {
                    covered[count-1].stop = covered[count-1].stop.max(loc.stop);
                } else {
                    covered[count] = loc;
                    count += 1;
                }
            }
            covered.truncate(count);
        }
        let uncovered = subtractRegionsWithProgress(included, covered, |_| Ok(()))?;
        let size = coveredSize(&uncovered);
        if size > 0 {
            let first = uncovered[0];
            let contig = self.dictionary.getSequenceByIndex(first.index)
                .and_then(|record| record.getSequenceName())
                .ok_or_else(|| internal("Missing dictionary contig"))?;
            throwOrWarn(warnOnError, format!(
                "A GVCF must cover the entire region. Found {size} loci with no VariantContext covering it. The first uncovered segment is:{}",
                first.toString(contig)
            ))?;
        }
        if failOnOverlap {
            if let Some(interval) = &self.firstOverlap {
                throwOrWarn(warnOnError, format!(
                    "This GVCF contained overlapping reference blocks.  The first overlapping interval is {interval}"
                ))?;
            }
        }
        Ok(())
    }
}

struct ValidateVariants<'a> {
    input: &'a str,
    validationTypes: Vec<&'static str>,
    referenceReader: Option<ReferenceContext>,
    dbsnp: Option<FeatureDataSource>,
    rsIDs: HashSet<String>,
    coverage: Option<GvcfCoverage>,
    skipFiltered: bool,
    warnOnError: bool,
}

impl ValidateVariants<'_> {
    /// The stream codec accepts only a sorted one-sample header, unfiltered
    /// one-base REF, "." ID, <NON_REF> and END-only INFO. In GVCF mode
    /// ALLELES is excluded, there is no ID to check and neither AN, AC nor
    /// AF is present. The complete path also leaves these genotypes lazy.
    /// Re-enter it before any warning or error needing a record rendering.
    fn applyBlock(&mut self, contig: &str, start: i32, end: i32, text: &str) -> HtsResult<bool> {
        let coverage = self.coverage.as_mut().expect("GVCF traversal");
        if start < coverage.previousStart {
            return Ok(false);
        }
        if let Some(reader) = &mut self.referenceReader {
            let bases = reader.getWindowBases(contig, start, start)?;
            if text.split('\t').nth(3).is_none_or(|reported| reported.as_bytes() != bases.as_ref()) {
                return Ok(false);
            }
        }
        let loc = coverage.location(contig, start, end)?;
        coverage.addInterval(contig, loc, true)?;
        Ok(true)
    }

    fn traverseGVCF(&mut self, reader: &mut VCFStreamReader, ranges: &[SimpleInterval]) -> HtsResult<()> {
        let header = reader.getHeader().clone();
        let mut codec = None;
        let mut previous = None;
        for i in 0..ranges.len().max(1) {
            let mut records = cursor(reader, ranges.get(i))?;
            for record in records.by_ref() {
                let record = record.map_err(user)?;
                if overlaps_previous(previous, &record) { continue; }
                match record {
                    VCFStreamRecord::Parsed(vc) => self.apply(*vc)?,
                    VCFStreamRecord::ReferenceBlock { ref line, .. } => {
                        if !self.applyBlock(record.getContig().expect("reference block contig"),
                            record.getStart(), record.getEnd(), line)? {
                            if codec.is_none() {
                                let version = header.getVCFHeaderVersion().unwrap_or(VCFHeaderVersion::VCF4_2);
                                let mut parser = VCFCodec::default();
                                parser.setVCFHeader(header.clone(), version).map_err(user)?;
                                codec = Some(parser);
                            }
                            let vc = codec.as_mut().unwrap().decode(line).map_err(user)?
                                .ok_or_else(|| internal("Unexpected empty reference block"))?;
                            self.apply(vc)?;
                        }
                    }
                }
            }
            records.close();
            previous = ranges.get(i);
        }
        Ok(())
    }

    fn apply(&mut self, vc: VariantContext) -> HtsResult<()> {
        if self.skipFiltered && vc.getCommonInfo().isFiltered() {
            return Ok(());
        }
        // Even when REF or IDS validation is excluded, GATK obtains these
        // inputs before constructing the optional coverage entry.
        let observed = if let Some(reader) = &mut self.referenceReader {
            let end = vc.getStart().wrapping_add(vc.getReference().length()).wrapping_sub(1);
            let bases = reader.getWindowBases(vc.getContig(), vc.getStart(), end)?;
            Some(Allele::create(bases.as_ref(), false).map_err(|e|
                exception(e.className(), e.getMessage()))?)
        } else {
            None
        };
        if let Some(db) = &mut self.dbsnp {
            let records = db.getValues(vc.getContig(), vc.getStart(), vc.getEnd(),
                DEFAULT_DRIVING_VARIANTS_LOOKAHEAD_BASES)?;
            self.rsIDs.clear();
            for feature in records {
                let ids = feature.getID();
                if ids.is_empty() {
                    self.rsIDs.insert(String::new());
                } else if let Some(rest) = ids.trim_end_matches(';').split_once(';') {
                    self.rsIDs.insert(rest.0.to_owned());
                    self.rsIDs.extend(rest.1.split(';').map(str::to_owned));
                } else if !ids.trim_end_matches(';').is_empty() {
                    self.rsIDs.insert(ids.trim_end_matches(';').to_owned());
                }
            }
        }
        if let Some(coverage) = &mut self.coverage {
            coverage.addGVCFRecord(&vc, self.warnOnError)?;
        }
        for &kind in &self.validationTypes {
            if let Err(error) = applyValidationType(&vc, observed.as_ref(), &self.rsIDs, kind) {
                if !error.className().starts_with("htsjdk.tribble.TribbleException") {
                    return Err(exception(error.className(), &error));
                }
                throwOrWarn(self.warnOnError, format!(
                    "Input {} fails strict validation of type {kind}: {error}", self.input
                ))?;
            }
        }
        Ok(())
    }
}

fn execute(args: &ParsedArguments<'_>) -> HtsResult<()> {
    let exclude = args.values("validation-type-to-exclude");
    for value in exclude {
        if value != "ALL" && !CONCRETE_TYPES.contains(&value.as_str()) {
            return Err(Failure(1, format!(
                "Argument validation-type-to-exclude has a bad value: {value}. '{value}' is not a valid value for ValidationType. Allowed values are Possible values: {{ALL, REF, IDS, ALLELES, CHR_COUNTS}} "
            )));
        }
    }
    if args.has(DO_NOT_VALIDATE_FILTERED_RECORDS) {
        let mutex = [GVCF_VALIDATE, "fail-gvcf-on-overlap"].into_iter()
            .filter(|key| args.has(key)).collect::<Vec<_>>();
        if !mutex.is_empty() {
            return Err(Failure(1, format!(
                "Argument '{DO_NOT_VALIDATE_FILTERED_RECORDS}' cannot be used in conjunction with argument(s) {}",
                mutex.join(" ")
            )));
        }
    }
    let mut resources = Vec::new();
    let mut walker = if let Some(raw) = args.get("sequence-dictionary") {
        let master = getMasterSequenceDictionary(raw)?;
        VariantWalkerBase::newWithDictionary(args, &mut resources, Some(&master),
            |_, _| Ok(Some(master.clone())))?
    } else {
        VariantWalkerBase::new(args, &mut resources)?
    };
    let gvcf = enabled(args, GVCF_VALIDATE, false);
    let coverage = if gvcf {
        let dictionary = walker.getBestAvailableSequenceDictionary().ok_or_else(||
            user("Validating a GVCF requires a sequence dictionary but no dictionary was able to be constructed from your input."))?;
        Some(GvcfCoverage {
            dictionary: dictionary.clone(), genomeLocSortedSet: Vec::new(),
            previousStart: -1, previousIntervalIsReference: true, firstOverlap: None,
        })
    } else {
        None
    };
    let validationTypes = calculateValidationTypesToApply(exclude, gvcf, args.has("reference"))?;
    let dbsnp = resources.pop();
    if dbsnp.is_none() && (validationTypes.contains(&"ALL") || validationTypes.contains(&"IDS")) {
        warn("IDS validation cannot be done because no DBSNP file was provided");
        warn("Other possible validations will still be performed");
    }
    if !args.has("reference") && (validationTypes.contains(&"ALL") || validationTypes.contains(&"REF")) {
        warn("REF validation cannot be done because no reference file was provided");
        warn("Other possible validations will still be performed");
    }
    let reference = args.get("reference").map(HtsPath::new).transpose().map_err(user)?;
    let referenceReader = reference.as_ref().map(IOPath::toPath).transpose().map_err(user)?
        .map(ReferenceContext::new).transpose()?;
    let warnOnError = enabled(args, "warn-on-errors", false);
    let mut tool = ValidateVariants {
        input: args.get("variant").expect("required variant input"),
        validationTypes, referenceReader, dbsnp, rsIDs: HashSet::new(), coverage,
        skipFiltered: enabled(args, DO_NOT_VALIDATE_FILTERED_RECORDS, false), warnOnError,
    };
    let status = (if gvcf && tool.dbsnp.is_none() && tool.input.ends_with(".vcf.gz") &&
        std::path::Path::new(tool.input).is_file() {
        let mut reader = VCFStreamReader::openWithRequirement(
            std::path::Path::new(tool.input), None, false).map_err(user)?;
        let result = tool.traverseGVCF(&mut reader, walker.getIntervals());
        let closed = reader.close().map_err(user);
        result.and(closed)
    } else {
        walker.traverse(|vc| tool.apply(vc))
    }).and_then(|()| {
        if let Some(coverage) = tool.coverage.as_mut() {
            coverage.onTraversalSuccess(walker.getIntervals(),
                enabled(args, "fail-gvcf-on-overlap", false), warnOnError)?;
        }
        Ok(())
    });
    let referenceClosed = tool.referenceReader.map(ReferenceContext::close).transpose();
    let closed = walker.close();
    status?;
    referenceClosed?;
    closed
}

pub fn run_os(args: &[impl AsRef<OsStr>]) -> ExitCode {
    run_cli_with_usage("ValidateVariants", args, OPTIONS, execute)
}
