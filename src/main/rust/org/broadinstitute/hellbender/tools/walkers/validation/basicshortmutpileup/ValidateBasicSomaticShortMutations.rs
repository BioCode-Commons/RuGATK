//! Local indexed BAM and VCF traversal for GATK 4.7.0.0.
#![allow(non_snake_case)]
use crate::{
    allele_pileup_counter::AllelePileupCounter,
    basic_somatic_short_mutation_validator::{
        calculateBasicValidationResult, isAbleToValidateGenotype,
    },
    basic_validation_result::BasicValidationResult,
    concordance_summary_record::{self, ConcordanceSummaryRecord},
    failure::{Failure, HtsResult},
    gatk_tool_native::sequences,
    queryname_sam::exception,
    read_pileup::variant::Element,
    read_walker_native::wellformedReadFilter,
    reads_context::{ReadsContext, ReadsDataSource},
    sequence_dictionary_utils::validateDictionaries,
    simple_interval::SimpleInterval,
    variant_walker::native::user,
    variant_walker_base_native::{
        enabled, getDefaultToolVCFHeaderLines, internal, run_cli, writerError, VariantWalkerBase,
    },
};
use ruhtsjdk::htsjdk::{
    io::{HtsPath, IOPath},
    samtools::SAMRecord,
    variant::{
        variantcontext::{
            writer::VariantContextWriter, Genotype, VariantAttribute, VariantContext,
            VariantContextBuilder,
        },
        vcf::{
            VCFHeader, VCFHeaderLineCount as Count, VCFHeaderLineType as Kind, VCFInfoHeaderLine,
        },
    },
};
use rupicard_barclay::argparser::command_line_argument_parser::{
    ArgumentSpec as Spec, ParsedArguments,
};
use rupicard_jdk::java::lang::{double, integer, j_str::JStr};
use std::{ffi::OsStr, process::ExitCode, sync::Arc};

const TOOL: &str = "ValidateBasicSomaticShortMutations";
const OPTIONS: &[Spec<'static>] = &[
    Spec::new("discovery-sample-name", "", false, false).required(),
    Spec::new("output", "O", false, false).required().taggable(),
    Spec::new("annotated-vcf", "", false, false).taggable(),
    Spec::new("summary", "", false, false).taggable(),
    Spec::new("min-power", "", false, false),
    Spec::new("max-validation-normal-count", "", false, false),
    Spec::new("val-case-sample-name", "", false, false).required(),
    Spec::new("val-control-sample-name", "", false, false).required(),
    Spec::new("min-base-quality-cutoff", "", false, false),
    Spec::new("input", "I", false, true).taggable().required(),
    Spec::new("read-index", "", false, true),
    Spec::new("reference", "R", false, false)
        .taggable()
        .required(),
    Spec::new("disable-tool-default-read-filters", "", true, false),
];

struct Candidate {
    vc: VariantContext,
    gt: Arc<Genotype>,
}
struct ValidateBasicSomaticShortMutations<'a> {
    discoverySampleInVcf: &'a str,
    validationCaseName: &'a str,
    validationControlName: &'a str,
    minPower: f64,
    maxValidationNormalCount: i32,
    minBqCutoff: i32,
    defaultFilters: bool,
    reads: Vec<ReadsDataSource>,
    vcfWriter: Option<Box<dyn VariantContextWriter>>,
    results: Vec<BasicValidationResult>,
    summary: [ConcordanceSummaryRecord; 2],
}

impl ValidateBasicSomaticShortMutations<'_> {
    fn onTraversalStart(
        &mut self,
        source: &mut VariantWalkerBase,
        args: &ParsedArguments<'_>,
    ) -> HtsResult<()> {
        let Some(path) = args.get("annotated-vcf") else {
            return Ok(());
        };
        let input = source.getHeaderForVariants();
        let mut lines = input.getMetaDataInSortedOrder().map_err(internal)?;
        lines.push(
            VCFInfoHeaderLine::new(
                "POWER",
                1,
                Kind::Float,
                "Power to validate variant in validation bam.",
            )
            .map_err(internal)?
            .into(),
        );
        lines.push(
            VCFInfoHeaderLine::new(
                "VAL_AD",
                Count::A,
                Kind::Integer,
                "Ref and alt allele count in validation bam.",
            )
            .map_err(internal)?
            .into(),
        );
        lines.push(
            VCFInfoHeaderLine::new(
                "JUDGMENT",
                1,
                Kind::String,
                "Validation judgment: validated, unvalidated, or skipped.",
            )
            .map_err(internal)?
            .into(),
        );
        getDefaultToolVCFHeaderLines(
            &mut lines,
            args,
            TOOL,
            &[
                ("discovery-sample-name", None),
                ("output", None),
                ("annotated-vcf", None),
                ("summary", None),
                ("min-power", Some("0.9")),
                ("max-validation-normal-count", Some("1")),
                ("val-case-sample-name", None),
                ("val-control-sample-name", None),
                ("min-base-quality-cutoff", Some("20")),
            ],
        )?;
        let header = VCFHeader::fromMetaDataAndSamples(lines, input.getGenotypeSamples().to_vec())
            .map_err(internal)?;
        self.vcfWriter = Some(source.createVCFWriterAt(args, path)?);
        self.vcfWriter
            .as_mut()
            .unwrap()
            .writeHeader(&header)
            .map_err(internal)
    }
    fn isCandidate(
        &self,
        vc: &VariantContext,
        reason: &mut Option<String>,
    ) -> HtsResult<Option<Arc<Genotype>>> {
        let gt = vc
            .getGenotype(self.discoverySampleInVcf)
            .map_err(internal)?
            .ok_or_else(|| {
                exception(
                    "java.lang.IllegalArgumentException",
                    "Null object is not allowed here.",
                )
            })?;
        let reference = vc.getReference();
        if reference.isSymbolic() {
            return Ok(None);
        }
        Ok(isAbleToValidateGenotype(gt, reference, reason)?.then(|| Arc::clone(gt)))
    }

    fn skip(&mut self, vc: &VariantContext) -> HtsResult<()> {
        if !vc.getReference().isSymbolic() {
            if let Some(w) = &mut self.vcfWriter {
                let mut b = VariantContextBuilder::fromVariant(vc);
                b.attribute("JUDGMENT", "SKIPPED");
                w.add(b.makeOwned().map_err(internal)?)
                    .map_err(writerError)?;
            }
        }
        Ok(())
    }

    fn query(&mut self, variants: &[Candidate]) -> HtsResult<(Vec<SAMRecord>, Vec<Vec<usize>>)> {
        let regions = variants
            .iter()
            .map(|c| {
                SimpleInterval::new(Some(c.vc.getContig()), c.vc.getStart(), c.vc.getEnd())
                    .map_err(user)
            })
            .collect::<HtsResult<Vec<_>>>()?;
        let intervals = regions.iter().collect::<Vec<_>>();
        let mut reads = Vec::new();
        let mut at = vec![Vec::new(); variants.len()];
        for input in &mut self.reads {
            let mut ctx = ReadsContext::new(
                Some(input),
                None,
                self.defaultFilters.then_some(wellformedReadFilter),
            );
            // Query only the union of valid discovery loci. Reads in a gap
            // must never be seen by a filter, validator, or pileup.
            for item in ctx.iteratorForIntervals(&intervals)? {
                let read = item?;
                if self.defaultFilters && read.getMappingQuality() == 0 {
                    continue;
                }
                let start = read.getAlignmentStart();
                let end = read.getAlignmentEnd().map_err(internal)?;
                let first = variants.partition_point(|v| v.vc.getStart() < start);
                let mut keep = false;
                for (vc, bucket) in variants[first..].iter().zip(&mut at[first..]) {
                    if vc.vc.getStart() > end {
                        break;
                    }
                    bucket.push(reads.len());
                    keep = true;
                }
                if keep {
                    reads.push(read);
                }
            }
        }
        Ok((reads, at))
    }

    fn applyBatch(&mut self, batch: &mut Vec<Candidate>) -> HtsResult<()> {
        if batch.is_empty() {
            return Ok(());
        }
        match self.query(batch) {
            Ok((reads, at)) => {
                for (vc, idx) in batch.drain(..).zip(at) {
                    self.apply(&vc, idx.into_iter().map(|i| &reads[i]))?;
                }
            }
            // Repeat as individual queries if the grouped reader failed.
            // No record was emitted yet. This preserves the first failing
            // locus and the same partial annotated VCF on an input error.
            Err(_) if batch.len() > 1 => {
                for vc in batch.drain(..) {
                    let (reads, _) = self.query(std::slice::from_ref(&vc))?;
                    self.apply(&vc, reads.iter())?;
                }
            }
            Err(e) => {
                batch.clear();
                return Err(e);
            }
        }
        Ok(())
    }

    fn traverse(&mut self, source: &mut VariantWalkerBase) -> HtsResult<()> {
        let mut batch = Vec::<Candidate>::with_capacity(32);
        let traversal = source.traverseWithReadAhead(|vc| {
            if batch.len() == 32
                || batch.last().is_some_and(|v| {
                    v.vc.getContig() != vc.getContig() || v.vc.getStart() > vc.getStart()
                })
                || batch
                    .first()
                    .is_some_and(|v| vc.getStart().saturating_sub(v.vc.getStart()) > 16_384)
            {
                self.applyBatch(&mut batch)?;
            }
            // A skipped genotype can follow a failing BAM query. Delay its
            // diagnostic until the preceding sites have run in traversal order.
            let mut reason = None;
            match self.isCandidate(&vc, &mut reason) {
                Ok(Some(gt)) => batch.push(Candidate { vc, gt }),
                status => {
                    self.applyBatch(&mut batch)?;
                    status?;
                    if let Some(message) = reason {
                        eprintln!("{message}");
                    }
                    self.skip(&vc)?;
                }
            }
            Ok(())
        });
        if !batch.is_empty() {
            self.applyBatch(&mut batch)?;
        }
        traversal
    }

    fn apply<'b>(
        &mut self,
        c: &Candidate,
        reads: impl Iterator<Item = &'b SAMRecord>,
    ) -> HtsResult<()> {
        let (vc, gt) = (&c.vc, c.gt.as_ref());
        let reference = vc.getReference();
        let alt = &gt.getAlleles()[1];
        let mut normal = Vec::new();
        let mut tumor = Vec::new();
        let mut cigar = Vec::new();
        for read in reads {
            let Some(pe) = Element::new(read, vc.getStart(), &mut cigar)? else {
                continue;
            };
            let sample = read
                .getReadGroup()
                .map_err(internal)?
                .and_then(|rg| rg.getSample())
                .unwrap_or("__UNKNOWN__");
            if sample == self.validationControlName {
                normal.push(pe);
            }
            if sample == self.validationCaseName {
                tumor.push(pe);
            }
        }
        if normal.is_empty() {
            return Ok(());
        }
        let mut counter =
            AllelePileupCounter::new(reference, vc.getAlternateAlleles(), self.minBqCutoff)?;
        counter.addPileup(&tumor)?;
        let (valRef, valAlt) = (counter.getCount(reference), counter.getCount(alt));
        let result=calculateBasicValidationResult(vc,gt,&normal,valAlt,valRef.wrapping_add(valAlt),self.minBqCutoff)?
            .ok_or_else(||exception("java.lang.NullPointerException","Cannot invoke getNumAltSupportingReadsInNormal() because basicValidationResult is null"))?;
        let normalArtifact =
            result.numAltSupportingReadsInNormal > i64::from(self.maxValidationNormalCount);
        let validated = !normalArtifact && result.isOutOfNoiseFloor;
        let powered = normalArtifact || result.power > self.minPower;
        let summary = &mut self.summary[usize::from(!vc.isSNP())];
        if validated {
            summary.true_positives = summary.true_positives.wrapping_add(1);
        } else if powered {
            summary.false_positives = summary.false_positives.wrapping_add(1);
        }
        if let Some(w) = &mut self.vcfWriter {
            let mut b = VariantContextBuilder::fromVariant(vc);
            b.attribute(
                "JUDGMENT",
                if validated {
                    "VALIDATED"
                } else {
                    "UNVALIDATED"
                },
            );
            b.attribute("POWER", VariantAttribute::Double(result.power));
            b.attribute("VAL_AD", VariantAttribute::Integers(vec![valRef, valAlt]));
            w.add(b.makeOwned().map_err(internal)?)
                .map_err(writerError)?;
        }
        self.results.push(result);
        Ok(())
    }
    fn onTraversalSuccess(&self, args: &ParsedArguments<'_>) -> HtsResult<()> {
        BasicValidationResult::write(&self.results, args.get("output").unwrap())?;
        if let Some(path) = args.get("summary") {
            let p = HtsPath::new(path).map_err(user)?;
            let path = p
                .toPath()
                .map_err(user)?
                .to_str()
                .ok_or_else(|| user("Invalid summary path"))?;
            concordance_summary_record::write(path, &self.summary)?;
        }
        Ok(())
    }
    fn closeTool(self) -> HtsResult<()> {
        if let Some(mut w) = self.vcfWriter {
            w.close().map_err(internal)?;
        }
        for source in self.reads {
            source.close()?;
        }
        Ok(())
    }
}

fn execute(args: &ParsedArguments<'_>) -> HtsResult<()> {
    let int = |name: &str, default: i32| -> HtsResult<i32> {
        let Some(s) = args.get(name) else {
            return Ok(default);
        };
        integer::parseInt(&JStr::from(s)).map_err(|_|Failure(1,format!(
            "Argument {name} has a bad value: {s}. Failure constructing 'Integer' from the string '{s}'.")))
    };
    let minPower=match args.get("min-power") {
        Some(s)=>double::parseDouble(&JStr::from(s)).map_err(|_|Failure(1,format!(
            "Argument min-power has a bad value: {s}. Failure constructing 'Double' from the string '{s}'.")))?,
        None=>0.9,
    };
    let maxValidationNormalCount = int("max-validation-normal-count", 1)?;
    let minBqCutoff = int("min-base-quality-cutoff", 20)?;
    let indexes = args.values("read-index");
    let inputs = args.values("input");
    if !indexes.is_empty() && indexes.len() != inputs.len() {
        return Err(user(format!("Must have the same number of BAM/CRAM/SAM paths and indices. Saw {} BAM/CRAM/SAMs but {} indices",inputs.len(),indexes.len())));
    }
    let mut reads = Vec::new();
    for (i, input) in inputs.iter().enumerate() {
        reads.push(ReadsDataSource::open(
            input,
            indexes.get(i).map(String::as_str),
        )?);
    }
    let mut source =
        VariantWalkerBase::newWithDictionary(args, &mut Vec::new(), None, |driving, reference| {
            if !enabled(args, "disable-sequence-dictionary-validation", false) {
                if let Some(r) = reference {
                    let rs = sequences(r)?;
                    for read in &reads {
                        validateDictionaries(
                            "reference",
                            &rs,
                            "reads",
                            &sequences(read.getSequenceDictionary()?)?,
                            false,
                        )?;
                    }
                }
            }
            Ok(driving
                .filter(|d| {
                    d.getSequences()
                        .iter()
                        .any(|seq| seq.getSequenceLength() != 0)
                })
                .or(reference)
                .or(driving)
                .cloned())
        })?;
    let summary = |variant_type| ConcordanceSummaryRecord {
        variant_type,
        true_positives: 0,
        false_positives: 0,
        false_negatives: 0,
    };
    let mut tool = ValidateBasicSomaticShortMutations {
        discoverySampleInVcf: args.get("discovery-sample-name").unwrap(),
        validationCaseName: args.get("val-case-sample-name").unwrap(),
        validationControlName: args.get("val-control-sample-name").unwrap(),
        minPower,
        maxValidationNormalCount,
        minBqCutoff,
        defaultFilters: !enabled(args, "disable-tool-default-read-filters", false),
        reads,
        vcfWriter: None,
        results: Vec::new(),
        summary: [summary("SNP"), summary("INDEL")],
    };
    let status = tool
        .onTraversalStart(&mut source, args)
        .and_then(|()| tool.traverse(&mut source))
        .and_then(|()| tool.onTraversalSuccess(args));
    let closed = tool.closeTool();
    status?;
    closed?;
    source.close()?;
    println!("Tool returned:\nSUCCESS");
    Ok(())
}
pub fn run_os(args: &[impl AsRef<OsStr>]) -> ExitCode {
    run_cli(args, OPTIONS, execute)
}
