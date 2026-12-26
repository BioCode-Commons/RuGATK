//! GATK 4.7.0.0 ReferenceBlockConcordance.
#![allow(non_snake_case)]
use crate::{
    abstract_concordance_walker::{
        appendWalkerArguments, getDateTimeForDisplay, AbstractConcordanceWalker, TruthVersusEval,
    },
    failure::{Failure, HtsResult},
    reference_context_native::ReferenceContext,
    simple_interval::SimpleInterval,
    variant_walker::native::{arguments, report, set_once},
};
use ruhtsjdk::htsjdk::{
    io::{HtsPath, IOPath},
    samtools::{
        metrics::{MetricsFile, StringHeader},
        util::{Histogram, Locatable},
    },
    variant::{
        variantcontext::VariantContext,
        vcf::{
            VCFCodec, VCFHeader, VCFHeaderVersion,
            VCFStreamRecord::{self, Parsed, ReferenceBlock},
        },
    },
};
use std::{
    collections::BTreeMap,
    ffi::OsStr,
    io::{BufWriter, Write},
    process::ExitCode,
};

const TRUTH_BLOCK_HISTOGRAM_LONG_NAME: &str = "truth-block-histogram";
const EVAL_BLOCK_HISTOGRAM_LONG_NAME: &str = "eval-block-histogram";
const CONFIDENCE_CONCORDANCE_HISTOGRAM_LONG_NAME: &str = "confidence-concordance-histogram";

struct Block {
    interval: SimpleInterval,
    gq: i32,
}

#[derive(Default)]
struct ReferenceBlockConcordance {
    truthBlockHistogram: Histogram<String>,
    evalBlockHistogram: Histogram<String>,
    confidenceConcordanceHistogram: Histogram<String>,
    currentTruthVariantContext: Option<Block>,
    currentEvalVariantContext: Option<Block>,
    truthDecoder: VCFCodec,
    evalDecoder: VCFCodec,
    // One pending record per iterator. Kept apart from the two overlapping
    // blocks above, which can remain active through multiple events.
    pendingTruthGQ: Option<i32>,
    pendingEvalGQ: Option<i32>,
}

#[track_caller]
fn internal(error: impl std::fmt::Display) -> Failure {
    Failure(
        3,
        format!("{error}\nRust source: {}", std::panic::Location::caller()),
    )
}

impl ReferenceBlockConcordance {
    fn isHomRef(vc: &VariantContext) -> HtsResult<bool> {
        Ok(vc.getGenotypes().get(0).map_err(internal)?.isHomRef())
    }

    // Specialize only the exact single-sample HaplotypeCaller layout.
    // Other FORMAT orders, missing fields, non-integral GQ and noncanonical
    // genotype text use the full VCFCodec with the input's own header.
    fn homRefGQ(line: &str) -> Option<i32> {
        let (prefix, sample) = line.rsplit_once('\t')?;
        if !prefix.ends_with("\tGT:DP:GQ:MIN_DP:PL") {
            return None;
        }
        let mut values = sample.strip_prefix("0/0:")?.split(':');
        let dp = values.next()?.parse::<i32>().ok()?;
        let gq = values.next()?.parse::<i32>().ok()?;
        let minimum = values.next()?.parse::<i32>().ok()?;
        let mut pl = values.next()?.split(',');
        for _ in 0..3 {
            pl.next()?.parse::<i32>().ok()?;
        }
        if dp < 0 || minimum < 0 || gq < 0 || values.next().is_some() || pl.next().is_some() {
            return None;
        }
        Some(gq)
    }

    fn extractLengthAndGQ(record: &VCFStreamRecord, projected: Option<i32>) -> HtsResult<Block> {
        let gq = match record {
            ReferenceBlock { .. } => {
                projected.ok_or_else(|| internal("Missing reference-block genotype quality"))?
            }
            Parsed(vc) => {
                if vc.getNSamples() != 1 {
                    let variant = vc.toStringDecodeGenotypes().map_err(internal)?;
                    return Err(internal(format!(
                        "java.lang.IllegalStateException: A multisample GVCF file was provided, however, only single sample GVCFs are currently supported. This occurred when reading \"{variant}\"."
                    )));
                }
                vc.getGenotypes().get(0).map_err(internal)?.getGQ()
            }
        };
        let interval = SimpleInterval::new(record.getContig(), record.getStart(), record.getEnd())
            .map_err(internal)?;
        Ok(Block { interval, gq })
    }

    fn onTraversalSuccess(
        self,
        output: [&str; 3],
        command: &str,
        started: &str,
    ) -> HtsResult<&'static str> {
        let histograms = [
            self.truthBlockHistogram,
            self.evalBlockHistogram,
            self.confidenceConcordanceHistogram,
        ];
        for (histogram, path) in histograms.into_iter().zip(output) {
            let mut metrics = MetricsFile::<String>::new();
            metrics.addHeader(StringHeader::withValue(command).map_err(internal)?);
            metrics.addHeader(StringHeader::withValue(started).map_err(internal)?);
            metrics.addHistogram(histogram);
            let stream = HtsPath::new(path)
                .and_then(|path| path.getOutputStream())
                .map_err(|e| internal(format!("{}: {}", e.className(), e.getMessage())))?;
            let mut out = BufWriter::new(stream);
            metrics.write(&mut out).map_err(internal)?;
            out.flush().map_err(internal)?;
        }
        Ok("SUCCESS")
    }
}

impl AbstractConcordanceWalker for ReferenceBlockConcordance {
    fn onTraversalStart(
        &mut self,
        truthHeader: &VCFHeader,
        evalHeader: &VCFHeader,
    ) -> HtsResult<()> {
        for (codec, header) in [
            (&mut self.truthDecoder, truthHeader),
            (&mut self.evalDecoder, evalHeader),
        ] {
            let version = header
                .getVCFHeaderVersion()
                .unwrap_or(VCFHeaderVersion::VCF4_2);
            codec
                .setVCFHeader(header.clone(), version)
                .map_err(internal)?;
        }
        Ok(())
    }

    fn prepareVariant(
        &mut self,
        record: VCFStreamRecord,
        truth: bool,
    ) -> HtsResult<Option<VCFStreamRecord>> {
        let (decoder, pending) = if truth {
            (&mut self.truthDecoder, &mut self.pendingTruthGQ)
        } else {
            (&mut self.evalDecoder, &mut self.pendingEvalGQ)
        };
        *pending = None;
        let vc = match record {
            ReferenceBlock { ref line, .. } => {
                if let Some(gq) = Self::homRefGQ(line) {
                    *pending = Some(gq);
                    return Ok(Some(record));
                }
                Box::new(
                    decoder
                        .decode(line)
                        .map_err(internal)?
                        .ok_or_else(|| internal("Unexpected empty reference block"))?,
                )
            }
            Parsed(vc) => vc,
        };
        // Neither truth nor evaluation drops filtered hom-ref genotypes.
        Ok(Self::isHomRef(&vc)?.then_some(Parsed(vc)))
    }

    fn areVariantsAtSameLocusConcordant(
        _: &VCFStreamRecord,
        _: &VCFStreamRecord,
    ) -> HtsResult<bool> {
        Ok(true)
    }

    fn apply(&mut self, event: TruthVersusEval<'_>) -> HtsResult<()> {
        if let Some(truth) = event.truth {
            let block = Self::extractLengthAndGQ(truth, self.pendingTruthGQ.take())?;
            self.truthBlockHistogram
                .increment(format!("{},{}", block.interval.size(), block.gq));
            self.currentTruthVariantContext = Some(block);
        }
        if let Some(eval) = event.eval {
            let block = Self::extractLengthAndGQ(eval, self.pendingEvalGQ.take())?;
            self.evalBlockHistogram
                .increment(format!("{},{}", block.interval.size(), block.gq));
            self.currentEvalVariantContext = Some(block);
        }

        let locus = event.getTruthIfPresentElseEval();
        for active in [
            &mut self.currentTruthVariantContext,
            &mut self.currentEvalVariantContext,
        ] {
            if active.as_ref().is_some_and(|b| {
                Some(b.interval.getContig()) != locus.getContig()
                    || b.interval.getEnd() < locus.getStart()
                    || b.interval.getStart() > locus.getEnd()
            }) {
                *active = None;
            }
        }
        if let (Some(t), Some(e)) = (
            &self.currentTruthVariantContext,
            &self.currentEvalVariantContext,
        ) {
            if t.interval.overlaps(Some(&e.interval)) {
                let shared = t.interval.intersect(Some(&e.interval)).map_err(internal)?;
                self.confidenceConcordanceHistogram
                    .incrementBy(format!("{},{}", t.gq, e.gq), f64::from(shared.size()));
            }
        }
        Ok(())
    }
}

fn execute(args: &[impl AsRef<OsStr>]) -> HtsResult<()> {
    let (mut truth, mut eval, mut reference) = (None, None, None);
    let (mut tbh, mut ebh, mut cch) = (None, None, None);
    let intervals = arguments(args, |name, value| match name {
        "truth" => set_once(&mut truth, name, value),
        "eval" | "evaluation" => set_once(&mut eval, name, value),
        "R" | "reference" => set_once(&mut reference, name, value),
        "tbh" | TRUTH_BLOCK_HISTOGRAM_LONG_NAME => set_once(&mut tbh, name, value),
        "ebh" | EVAL_BLOCK_HISTOGRAM_LONG_NAME => set_once(&mut ebh, name, value),
        "cch" | CONFIDENCE_CONCORDANCE_HISTOGRAM_LONG_NAME => set_once(&mut cch, name, value),
        _ => Err(Failure(1, format!("{name} is not a recognized option"))),
    })?;
    let required = |name: &str| {
        Failure(
            1,
            format!("Argument {name} was missing: Argument '{name}' is required"),
        )
    };
    let tbh = tbh.ok_or_else(|| required(TRUTH_BLOCK_HISTOGRAM_LONG_NAME))?;
    let ebh = ebh.ok_or_else(|| required(EVAL_BLOCK_HISTOGRAM_LONG_NAME))?;
    let cch = cch.ok_or_else(|| required(CONFIDENCE_CONCORDANCE_HISTOGRAM_LONG_NAME))?;
    let truth = truth.ok_or_else(|| required("truth"))?;
    let eval = eval.ok_or_else(|| required("evaluation"))?;
    let mut command = format!(
        "ReferenceBlockConcordance --{TRUTH_BLOCK_HISTOGRAM_LONG_NAME} {tbh} --{EVAL_BLOCK_HISTOGRAM_LONG_NAME} {ebh} --{CONFIDENCE_CONCORDANCE_HISTOGRAM_LONG_NAME} {cch} --truth {truth} --evaluation {eval}"
    );
    for interval in &intervals {
        command.push_str(" --intervals ");
        command.push_str(interval);
    }
    if let Some(path) = reference {
        command.push_str(" --reference ");
        command.push_str(path);
    }
    let command = appendWalkerArguments(command, args, &mut BTreeMap::new());
    let started = format!("Started on: {}", getDateTimeForDisplay()?);
    let reference = reference.map(ReferenceContext::new).transpose()?;
    let mut tool = ReferenceBlockConcordance::default();
    tool.traverse(truth, eval, &intervals)?;
    let result = tool.onTraversalSuccess([tbh, ebh, cch], &command, &started)?;
    if let Some(reference) = reference {
        reference.close()?;
    }
    println!("Tool returned:\n{result}");
    Ok(())
}

pub fn run_cli_os(args: &[impl AsRef<OsStr>]) -> ExitCode {
    report(execute(args))
}
