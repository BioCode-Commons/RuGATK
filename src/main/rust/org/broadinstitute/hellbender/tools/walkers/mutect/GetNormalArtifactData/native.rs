//! GetNormalArtifactData.java. Accumulate a reduction of the two filtered pileups.
#![allow(non_snake_case)]
use crate::{
    base_utils::simpleBaseToBaseIndex,
    cigar_utils::CigarElement,
    failure::{Failure, HtsResult},
    gatk_tool_native::sequences,
    locus_walker_native::{traverse, LocusWalker, MAX_DEPTH_PER_SAMPLE_NAME},
    math_utils::maxElementIndexInt,
    mutect2_engine::{makeStandardMutect2ReadFilters, MIN_READ_LENGTH, READ_QUALITY_FILTER_THRESHOLD},
    normal_artifact_record_native::NormalArtifactRecord,
    pileup_element::PileupElement,
    queryname_sam::{exception, sam_error},
    read_walker_native::{library, sam::withReadLengthDefault, ReadsPathDataSource, ARGS},
    reference_context_native::ReferenceContext,
    required_interval_argument_collection::collectionWithFiles,
    sequence_dictionary_utils::validateDictionaries,
    variant_walker::native::{report, user},
};
use commons_math::{distribution::BinomialDistribution, special::regularized_beta_35};
use ruhtsjdk::htsjdk::{
    io::{HtsPath, IOPath},
    samtools::{QueryInterval, SAMRecord},
};
use rupicard_barclay::argparser::command_line_argument_parser::{
    ArgumentSpec as Spec, CommandLineArgumentParser, ParsedArguments,
};
use rupicard_jdk::java::{lang::{double, j_str::JStr}, util::random::Random};
use std::{collections::HashSet, ffi::OsStr, path::Path, process::ExitCode};

const ERROR_PROB_NAME: &str = "error-prob";
const DEFAULT_ERROR_PROB: f64 = 0.001;

#[derive(Default)]
struct ReadPileup {
    depth: i32,
    counts: [i32; 6],
    // GATK compares actual bytes before simpleBaseToBaseIndex. Both lower
    // case bases and '*' can map to a different byte's canonical index.
    upper: [i32; 4],
    stars: i32,
}

impl ReadPileup {
    fn incrementDepth(&mut self) {
        self.depth = self.depth.wrapping_add(1);
    }
    fn getBaseCounts(&self, refBase: u8) -> [i32; 6] {
        let mut counts = self.counts;
        let index = simpleBaseToBaseIndex(refBase);
        if index >= 0 {
            let i = index as usize;
            counts[i] = match refBase {
                b'*' => counts[0].wrapping_sub(self.stars),
                b'a' => self.upper[i].wrapping_add(self.stars),
                b'c' | b'g' | b't' => self.upper[i],
                _ => counts[i].wrapping_sub(self.upper[i]),
            };
        }
        counts
    }
}

struct GetNormalArtifactData {
    normalGroups: HashSet<String>,
    group: usize,
    cigar: Vec<CigarElement>,
    events: Vec<(usize, usize)>,
    errorProb: f64,
    rng: Random,
    data: Vec<NormalArtifactRecord>,
}

impl GetNormalArtifactData {
    fn cumulativeProbability(&self, n: i32, k: i32) -> HtsResult<f64> {
        // Distribution construction is deliberately delayed until the normal
        // count passes both tests. The bundled Commons Math uses FastMath.exp.
        BinomialDistribution::new(n, self.errorProb).map_err(|_| {
            exception("org.apache.commons.math3.exception.OutOfRangeException",
                format!("{} out of [0, 1] range", self.errorProb))
        })?;
        if k < 0 { return Ok(0.0); }
        if k >= n { return Ok(1.0); }
        let beta = regularized_beta_35(self.errorProb, (k + 1) as u32, (n - k) as u32)
            .map_err(|e| Failure(3, format!("Binomial cumulative probability failed: {e:?}")))?;
        Ok(1.0 - beta)
    }
    fn onTraversalSuccess(&self, output: &str) -> HtsResult<()> {
        NormalArtifactRecord::writeToFile(&self.data, Path::new(output))
    }
}

impl LocusWalker for GetNormalArtifactData {
    type Pileup = [ReadPileup; 2];
    const INCLUDE_DELETIONS: bool = true;
    const CHECK_UNMAPPED: bool = true;
    const USE_QUALITIES: bool = false;
    const COVERED_REFERENCE_ONLY: bool = true;
    fn emitEmptyLoci(&self) -> bool { false }
    fn prepareRead(&mut self, read: &SAMRecord) -> HtsResult<()> {
        self.group = usize::from(!library::read_group(read)?.is_some_and(|id| self.normalGroups.contains(id)));
        self.events.clear();
        let cigar = read.getCigar().map_err(sam_error)?;
        if cigar.numCigarElements() <= 1 { return Ok(()); }
        self.cigar.clear();
        for item in cigar {
            let op = item.getOperator();
            self.cigar.push(CigarElement {
                length: item.getLength(),
                operator: op.enumToCharacter(),
                consumes_read_bases: op.consumesReadBases(),
                consumes_reference_bases: op.consumesReferenceBases(),
            });
        }
        // Only the last aligned base of a CIGAR operation can precede
        // an insertion or deletion. Sample and event lookup are per read.
        let mut offset = 0i32;
        for (i, item) in self.cigar.iter().enumerate() {
            if !item.consumes_read_bases { continue; }
            offset = offset.wrapping_add(item.length);
            if item.consumes_reference_bases && item.length > 0 {
                let last = offset.wrapping_sub(1);
                let pe = PileupElement::new(self.cigar.as_slice(), last, item, i as i32, item.length - 1);
                let bounds = |e| exception("java.lang.IndexOutOfBoundsException", e);
                if pe.isBeforeInsertion().map_err(bounds)? {
                    self.events.push((last as usize, 4));
                } else if pe.isBeforeDeletionStart().map_err(bounds)? {
                    self.events.push((last as usize, 5));
                }
            }
        }
        Ok(())
    }
    fn addDeletion(&self, pileup: &mut Self::Pileup) {
        pileup[self.group].incrementDepth();
    }
    fn addAlignedBase(&self, pileup: &mut Self::Pileup, offset: usize, base: u8, qual: i8) {
        if let Some(&(_, index)) = self.events.iter().find(|&&(at, _)| at == offset) {
            pileup[self.group].incrementDepth();
            let n = &mut pileup[self.group].counts[index];
            *n = n.wrapping_add(1);
        } else {
            self.addBase(pileup, base, qual);
        }
    }
    fn addBase(&self, pileup: &mut Self::Pileup, base: u8, _: i8) {
        pileup[self.group].incrementDepth();
        let index = simpleBaseToBaseIndex(base);
        if index < 0 { return; }
        let group = &mut pileup[self.group];
        let i = index as usize;
        group.counts[i] = group.counts[i].wrapping_add(1);
        if base == b'*' { group.stars = group.stars.wrapping_add(1); }
        if base.is_ascii_uppercase() { group.upper[i] = group.upper[i].wrapping_add(1); }
    }
    fn apply(&mut self, _: &str, _: i32, refBase: u8, pileup: &Self::Pileup) -> HtsResult<()> {
        let [normal, tumor] = pileup;
        let counts = normal.getBaseCounts(refBase);
        let best = maxElementIndexInt(&counts);
        let normalAltCount = counts[best];
        if normalAltCount == 0 || f64::from(normalAltCount) > 0.2 * f64::from(normal.depth) {
            return Ok(());
        }
        let tumorAltCount = tumor.getBaseCounts(refBase)[best];
        let tumorPValue = 1.0 - self.cumulativeProbability(tumor.depth, tumorAltCount - 1)?;
        let prob = 1.0 - tumorPValue;
        // Math.max propagates NaN. The random draw precedes the tumor AF check.
        let downsampling = if prob < 0.05 { 0.05 } else { prob };
        if self.rng.nextDouble() > downsampling || f64::from(tumorAltCount) > 0.5 * f64::from(tumor.depth) {
            return Ok(());
        }
        self.data.push(NormalArtifactRecord {
            normalAltCount, normalDepth: normal.depth, tumorAltCount, tumorDepth: tumor.depth,
            downsampling, r#type: if best < 4 { "SNV" } else { "INDEL" }.into(),
        });
        Ok(())
    }
}

fn run(args: &ParsedArguments<'_>) -> HtsResult<()> {
    let errorProb = match args.get(ERROR_PROB_NAME) {
        Some(s) => double::parseDouble(&JStr::from(s)).map_err(|_| Failure(1, format!(
            "Argument error-prob has a bad value: {s}. Failure constructing 'Double' from the string '{s}'.")))?,
        None => DEFAULT_ERROR_PROB,
    };
    let depth = crate::copy_number_argument_validation_utils::integer(args, MAX_DEPTH_PER_SAMPLE_NAME, 0)?;
    if depth > 0 {
        return Err(Failure(69, "LocusWalker downsampling is not available.".into()));
    }
    let mut filters = withReadLengthDefault(args, makeStandardMutect2ReadFilters(),
        READ_QUALITY_FILTER_THRESHOLD, Some(MIN_READ_LENGTH))?;
    for name in args.values("disable-read-filter") {
        if matches!(name.as_str(), "ReadLengthReadFilter" | "MappingQualityReadFilter") {
            crate::read_walker_native::filter_options::native::warning(&format!(
                "Values were supplied for ({name}) that is also disabled"));
        }
    }
    let reference = HtsPath::new(args.get("reference").unwrap()).map_err(user)?;
    let refPath = reference.toPath().map_err(user)?;
    let mut reference = ReferenceContext::new(refPath)?;
    let mut source = ReadsPathDataSource::new(args, Some(refPath))?;
    let header = source.getHeader();
    let dict = header.getSequenceDictionary();
    let master = reference.getSequenceDictionary()?;
    let specs = args.values("intervals").iter().map(String::as_str).collect::<Vec<_>>();
    let collection = collectionWithFiles(&specs, args, master)?;
    let (intervals, unmapped) = collection.getReadTraversalParameters(master)?;
    if args.get("disable-sequence-dictionary-validation") != Some("true") {
        validateDictionaries("reference", &sequences(master)?, "reads", &sequences(dict)?, source.has_cram)?;
    }
    let mut regions = Vec::new();
    if collection.intervalsSpecified() {
        for v in &intervals {
            regions.push(QueryInterval::new(dict.getSequenceIndex(v.getContig()), v.getStart(), v.getEnd()).map_err(user)?);
        }
    }
    let regions = QueryInterval::optimizeIntervals(&mut regions);
    source.setTraversalBounds(&regions, unmapped)?;
    if depth < 0 {
        return Err(Failure(1, format!("Argument max-depth-per-sample has a bad value: {depth}. should be a positive number")));
    }
    if intervals.is_empty() {
        return Err(exception("java.lang.IllegalArgumentException",
            "The collection is empty: collection must not be null or empty."));
    }
    let normalSamples = args.values("normal-sample");
    let normalGroups = header.getReadGroups().iter().filter_map(|rg| {
        let sample = rg.getSample()?;
        normalSamples.iter().any(|s| s == sample).then(|| rg.getReadGroupId().map(str::to_owned)).flatten()
    }).collect();
    let mut tool = GetNormalArtifactData {
        normalGroups, group: 0, errorProb, data: Vec::new(), events: Vec::new(), cigar: Vec::new(),
        rng: crate::utils::newRandomGenerator(),
    };
    let result = traverse(&mut tool, &mut source, &mut reference, &intervals, &regions, unmapped, &mut filters)
        .and_then(|_| tool.onTraversalSuccess(args.get("output").unwrap()));
    result.and(reference.close())?;
    println!("Tool returned:\nSUCCESS");
    Ok(())
}

fn instanceMain(argv: &[impl AsRef<OsStr>]) -> HtsResult<()> {
    let raw = argv.iter().map(|s| {
        s.as_ref().to_str().map(str::to_owned).ok_or("Invalid UTF-8 argument")
    }).collect::<Result<Vec<_>, _>>()?;
    let mut specs = vec![
        Spec::new("output", "O", false, false).required(),
        Spec::new("reference", "R", false, false).required(),
        Spec::new("normal-sample", "normal", false, true).required(),
        Spec::new(ERROR_PROB_NAME, "", false, false),
        Spec::new(MAX_DEPTH_PER_SAMPLE_NAME, "", false, false),
    ];
    specs.extend(ARGS.iter().filter(|s| !matches!(s.name, "output" | "reference")).copied());
    specs.extend(library::ARGUMENTS.iter().map(|(spec, _)| *spec));
    let parsed = CommandLineArgumentParser::new(&specs).parseArguments(&raw)
        .map_err(|e| Failure(1, e.message))?;
    run(&parsed)
}

pub fn run_os(args: &[impl AsRef<OsStr>]) -> ExitCode {
    report(instanceMain(args))
}
