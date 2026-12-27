//! Native ReadWalker entry for AddFlowSNVQuality using HTSJDK-compatible
//! records and the current tp/t0 flow matrix representation.
#![allow(non_snake_case)]
use crate::{
    add_flow_snv_quality_argument_collection::{AddFlowSNVQualityArgumentCollection, SnvqModeEnum},
    failure::{Failure, HtsResult},
    flow_based_argument_collection_native::{doubleArg, FlowBasedArgumentCollection},
    flow_based_read_native::FlowBasedRead,
    flow_based_read_utils_native::{calcFlowOrderLength, getReadGroupInfo, ReadGroupInfo},
    gatk_read_writer::GATKReadWriter,
    qual_quantizer::log10,
    quality_utils_bqsr::ERROR_PROB,
    queryname_sam::exception,
    read_walker_native::sam::{run_sam, traverse_sam, SAMWriterReadWalker},
    series_stats_native::SeriesStats,
};
use ruhtsjdk::htsjdk::samtools::{SAMRecord, SAMTagValue};
use rupicard_barclay::argparser::command_line_argument_parser::{
    ArgumentSpec as Spec, ParsedArguments,
};
use rupicard_jdk::java::lang::math;
use std::{
    collections::HashMap,
    ffi::OsString,
    fs::File,
    io::{self, BufWriter, Write},
    process::ExitCode,
};

pub(crate) struct AddFlowSNVQuality {
    fbargs: FlowBasedArgumentCollection,
    aqArgs: AddFlowSNVQualityArgumentCollection,
    minLikelihoodProbRate: f64,
    maxQualityScore: i32,
    groups: HashMap<String, ReadGroupInfo>,
    fbRead: FlowBasedRead,
    stats: [SeriesStats; 5],
    verbose: bool,
}
fn parseMode(value: &str) -> HtsResult<SnvqModeEnum> {
    use SnvqModeEnum::*;
    match value{
        "Legacy"=>Ok(Legacy),"Optimistic"=>Ok(Optimistic),"Pessimistic"=>Ok(Pessimistic),"Geometric"=>Ok(Geometric),
        _=>Err(Failure(1,format!("Argument snvq-mode has a bad value: {value}. '{value}' is not a valid value for SnvqModeEnum. Allowed values are Possible values: {{Legacy, Optimistic, Pessimistic, Geometric}} ")))
    }
}

impl SAMWriterReadWalker for AddFlowSNVQuality {
    const TOOL: &'static str = "AddFlowSNVQuality";
    const EXTRA_ARGS: &'static [Spec<'static>] = &[
        Spec::new("max-phred-score", "", false, false),
        Spec::new("keep-supplementary-alignments", "", true, false),
        Spec::new("include-qc-failed-read", "", true, false),
        Spec::new("snvq-mode", "", false, false),
        Spec::new("output-quality-attribute", "", false, false),
        Spec::new("debug-read-name", "", false, true),
        Spec::new("debug-collect-stats-into", "", false, false),
    ];
    fn run_os(args: &[OsString]) -> ExitCode {
        let mut specs = Self::EXTRA_ARGS.to_vec();
        specs.extend(
            FlowBasedArgumentCollection::ARGUMENTS
                .iter()
                .map(|(s, _)| *s),
        );
        run_sam(args, false, &specs, Self::execute)
    }
    fn new(args: &ParsedArguments<'_>) -> HtsResult<Self> {
        let fbargs = FlowBasedArgumentCollection::parse(args)?;
        let maxPhredScore = doubleArg(args, "max-phred-score", f64::NAN)?;
        let aqArgs = AddFlowSNVQualityArgumentCollection {
            maxPhredScore,
            keepSupplementaryAlignments: args.get("keep-supplementary-alignments") != Some("false"),
            includeQcFailedReads: args.get("include-qc-failed-read") != Some("false"),
            snvMode: Some(parseMode(args.get("snvq-mode").unwrap_or("Geometric"))?),
            outputQualityAttribute: args.get("output-quality-attribute").map(str::to_owned),
            debugReadName: args.values("debug-read-name").to_vec(),
            debugCollectStatsInto: args.get("debug-collect-stats-into").map(str::to_owned),
        };
        let (maxQualityScore, minLikelihoodProbRate) = if maxPhredScore.is_nan() {
            (60, 1e-6)
        } else if (0.0..=93.0).contains(&maxPhredScore) && maxPhredScore.fract() == 0.0 {
            (maxPhredScore as i32, ERROR_PROB[maxPhredScore as usize])
        } else {
            return Err(exception(
                "java.lang.UnsupportedOperationException",
                "native flow scoring currently requires integer max-phred-score in 0..93",
            ));
        };
        Ok(Self {
            fbargs,
            aqArgs,
            minLikelihoodProbRate,
            maxQualityScore,
            groups: HashMap::new(),
            fbRead: FlowBasedRead::default(),
            stats: Default::default(),
            verbose: !matches!(args.get("verbosity"), Some("WARNING" | "ERROR" | "SILENT")),
        })
    }
    fn apply(&mut self, writer: &mut impl GATKReadWriter, mut read: SAMRecord) -> HtsResult<()> {
        if read.getFlags() & 0x800 != 0 && !self.aqArgs.keepSupplementaryAlignments {
            return Ok(());
        }
        if read.getFlags() & 0x200 != 0 && !self.aqArgs.includeQcFailedReads {
            return Ok(());
        }
        if self.aqArgs.debugCollectStatsInto.is_some() {
            for &q in read.getBaseQualities().unwrap_or_default() {
                self.stats[0].addInt(q)
            }
        }
        self.addBaseQuality(&mut read)?;
        writer.addRead(read)
    }
    fn execute(args: &ParsedArguments<'_>) -> HtsResult<()> {
        traverse_sam(
            args,
            Self::DEFAULT_READ_FILTERS,
            |header| Ok((Self::new(args)?, Self::onTraversalStart(header, args)?)),
            |(tool, writer), read| tool.apply(writer, read),
            |(tool, writer)| {
                Self::closeTool(writer)?;
                if let Some(fname) = &tool.aqArgs.debugCollectStatsInto {
                    for (stats, kind) in tool.stats.iter().zip([
                        "inputQual",
                        "outputBQ",
                        "outputQAlt",
                        "outputQCalled",
                        "outputSumP",
                    ]) {
                        stats.csvWrite(&format!("{fname}.{kind}.csv"), tool.verbose)?;
                    }
                }
                Ok(())
            },
        )
    }
}

fn attrNameForNonCalledBase(base: u8) -> String {
    format!("q{}", base.to_ascii_lowercase() as char)
}
fn setTag(read: &mut SAMRecord, tag: &str, phred: &[u8]) -> HtsResult<()> {
    if tag.len() != 2
        || !tag.as_bytes()[0].is_ascii_alphabetic()
        || !tag.as_bytes()[1].is_ascii_alphanumeric()
    {
        return Err(exception("java.lang.IllegalArgumentException",format!("Read attribute {tag} invalid: attribute names must be non-null two-character Strings matching the pattern /[A-Za-z][A-Za-z0-9]/")));
    }
    let mut fastq = String::with_capacity(phred.len());
    for &q in phred {
        if q > 93 {
            return Err(exception(
                "java.lang.IllegalArgumentException",
                format!("Cannot encode phred score: {q}"),
            ));
        }
        fastq.push((q + b'!') as char)
    }
    read.setAttribute(tag, Some(SAMTagValue::String(fastq)))
        .map_err(|e| exception(e.className(), e))
}
fn getSnvq(sliceP: f64, p1: f64, p2: f64, mode: SnvqModeEnum) -> f64 {
    match mode {
        SnvqModeEnum::Legacy => sliceP,
        SnvqModeEnum::Optimistic => p1 * p2,
        SnvqModeEnum::Pessimistic => 1.0 - (1.0 - p1) * (1.0 - p2),
        SnvqModeEnum::Geometric => math::sqrt((p1 * p2) * (1.0 - (1.0 - p1) * (1.0 - p2))),
    }
}

fn generateSidedHmerBaseErrorProbability(
    fb: &FlowBasedRead,
    flow: usize,
    side: isize,
    mode: SnvqModeEnum,
    all: &mut [Vec<f64>],
    base: usize,
) {
    use crate::add_flow_base_quality::{sliceIsValid, sliceProb};
    let cycle = all.len();
    let start = flow.saturating_sub(cycle - 1);
    let end = (flow + cycle).min(fb.key.len());
    let dirs = [side, -side];
    let count = if fb.key[flow] == 1 { 2 } else { 1 };
    for &step in &dirs[..count] {
        let mut i = flow as isize + step;
        while i >= start as isize && i < end as isize {
            let dest = i as usize;
            if sliceIsValid(&fb.key[start..end], flow - start, dest - start, cycle) {
                // Only Legacy reads the complete slice product. Other modes
                // consume exactly its two modified terms.
                let slice = if mode == SnvqModeEnum::Legacy {
                    sliceProb(fb, start, end, Some((flow, dest)))
                } else {
                    0.0
                };
                all[dest % cycle][base] = getSnvq(slice, fb.bands[flow][0], fb.bands[dest][2], mode)
            }
            if fb.key[dest] != 0 {
                break;
            }
            i += step;
        }
    }
}
struct ReadProbs {
    baseProbs: Vec<f64>,
    snvqProbs: Vec<Vec<f64>>,
}
fn generateFlowReadBaseAndSNVQErrorProbabilities(
    fb: &FlowBasedRead,
    bases: &[u8],
    order: &[u8],
    min: f64,
    mode: SnvqModeEnum,
) -> HtsResult<ReadProbs> {
    let mut snvqProbs = vec![vec![min; bases.len()]; order.len()];
    let mut base = 0;
    for (flow, &run) in fb.key.iter().enumerate() {
        if run == 0 {
            continue;
        }
        generateSidedHmerBaseErrorProbability(fb, flow, -1, mode, &mut snvqProbs, base);
        base += run as usize;
        if run > 1 {
            generateSidedHmerBaseErrorProbability(fb, flow, 1, mode, &mut snvqProbs, base - 1)
        }
    }
    // The upstream final pass overwrites every provisional base probability
    // with one minus the probability of the called base.
    let mut baseProbs = Vec::with_capacity(bases.len());
    for (ofs, &called) in bases.iter().enumerate() {
        let mut altP = 0.0;
        let mut calledIndex = None;
        for (i, &nucleotide) in order.iter().enumerate() {
            if called != nucleotide {
                let p = math::max_f64(min, snvqProbs[i][ofs]);
                altP += p;
                snvqProbs[i][ofs] = p;
            } else {
                calledIndex = Some(i)
            }
        }
        let index = calledIndex.ok_or_else(|| {
            exception(
                "java.lang.ArrayIndexOutOfBoundsException",
                format!("Index -1 out of bounds for length {}", order.len()),
            )
        })?;
        let calledP = math::max_f64(0.0, 1.0 - altP);
        snvqProbs[index][ofs] = calledP;
        baseProbs.push(1.0 - calledP);
    }
    Ok(ReadProbs {
        baseProbs,
        snvqProbs,
    })
}

fn convertErrorProbToPhred(prob: &[f64], max: i32) -> Vec<u8> {
    prob.iter()
        .map(|&p| {
            if p == 0.0 {
                max as u8
            } else {
                math::round_f64(-10.0 * log10(p)) as u8
            }
        })
        .collect()
}
impl AddFlowSNVQuality {
    fn addBaseQuality(&mut self, read: &mut SAMRecord) -> HtsResult<()> {
        let rg = getReadGroupInfo(
            &mut self.groups,
            read,
            self.fbargs.flowMatrixMods.as_deref(),
        )?;
        self.fbRead
            .readFlowMatrix(read, rg, &self.fbargs, self.minLikelihoodProbRate)?;
        let order = &rg.flowOrder.as_bytes()[..calcFlowOrderLength(&rg.flowOrder)];
        if order.len() != 4 || !b"ACGT".iter().all(|b| order.contains(b)) {
            return Err(exception(
                "java.lang.UnsupportedOperationException",
                "native SNV probabilities require a four-base flow cycle",
            ));
        }
        let mode = self.aqArgs.snvMode.unwrap_or(SnvqModeEnum::Geometric);
        let probs = generateFlowReadBaseAndSNVQErrorProbabilities(
            &self.fbRead,
            read.getReadBases().unwrap_or_default(),
            order,
            self.minLikelihoodProbRate,
            mode,
        )?;
        let q = convertErrorProbToPhred(&probs.baseProbs, self.maxQualityScore);
        if let Some(tag) = &self.aqArgs.outputQualityAttribute {
            setTag(read, tag, &q)?;
        } else {
            read.setBaseQualities(q)
        }
        for (&n, band) in order.iter().zip(&probs.snvqProbs) {
            setTag(
                read,
                &attrNameForNonCalledBase(n),
                &convertErrorProbToPhred(band, self.maxQualityScore),
            )?;
        }
        if let Some(path) = &self.aqArgs.debugCollectStatsInto {
            collectOutputStats(
                &mut self.stats,
                read,
                order,
                self.aqArgs.outputQualityAttribute.as_deref(),
            )?;
            if let Some(name) = read
                .getReadName()
                .filter(|n| self.aqArgs.debugReadName.iter().any(|s| s == *n))
            {
                dumpOutputRead(
                    read,
                    order,
                    self.aqArgs.outputQualityAttribute.as_deref(),
                    &format!("{path}.{name}.csv"),
                )?;
            }
        }
        Ok(())
    }
}
fn text<'a>(read: &'a SAMRecord, tag: &str) -> HtsResult<&'a [u8]> {
    read.getStringAttribute(tag)
        .map_err(|e| exception(e.className(), e))?
        .map(str::as_bytes)
        .ok_or_else(|| exception("java.lang.NullPointerException", format!("missing {tag}")))
}
fn collectOutputStats(
    stats: &mut [SeriesStats; 5],
    read: &SAMRecord,
    order: &[u8],
    output: Option<&str>,
) -> HtsResult<()> {
    if let Some(tag) = output {
        for &q in text(read, tag)? {
            stats[1].addInt(q - b'!')
        }
    } else {
        for &q in read.getBaseQualities().unwrap_or_default() {
            stats[1].addInt(q)
        }
    }
    let bases = read.getReadBases().unwrap_or_default();
    let mut sum = vec![0.0; bases.len()];
    for &n in order {
        let qs = text(read, &attrNameForNonCalledBase(n))?;
        for (ofs, &ch) in qs.iter().enumerate() {
            let q = ch - b'!';
            stats[if bases[ofs] == n { 3 } else { 2 }].addInt(q);
            sum[ofs] += ERROR_PROB[q as usize];
        }
    }
    for p in sum {
        stats[4].add(p)
    }
    Ok(())
}
fn dumpOutputRead(
    read: &SAMRecord,
    order: &[u8],
    output: Option<&str>,
    file: &str,
) -> HtsResult<()> {
    let bases = read.getReadBases().unwrap_or_default();
    let quals = read.getBaseQualities().unwrap_or_default();
    let tp = read
        .getSignedByteArrayAttribute("tp")
        .map_err(|e| exception(e.className(), e))?
        .map(|a| a.toVec())
        .unwrap_or_default();
    let t0 = text(read, "t0")?;
    let bq = output.map(|tag| text(read, tag)).transpose()?;
    let tags = order
        .iter()
        .map(|&n| attrNameForNonCalledBase(n))
        .collect::<Vec<_>>();
    let scores = tags
        .iter()
        .map(|tag| text(read, tag))
        .collect::<HtsResult<Vec<_>>>()?;
    if t0.len() < bases.len() {
        return Err(exception(
            "java.lang.ArrayIndexOutOfBoundsException",
            format!("Index {} out of bounds for length {}", t0.len(), t0.len()),
        ));
    }
    let write = || -> io::Result<()> {
        let mut out = BufWriter::new(File::create(file)?);
        writeln!(out, "pos,base,qual,tp,t0,bq,{},qCalled", tags.join(","))?;
        for (i, &b) in bases.iter().enumerate() {
            write!(
                out,
                "{i},{},{},{},{}",
                b as char,
                quals[i],
                tp[i] as i8,
                t0[i] - b'!'
            )?;
            if let Some(q) = bq {
                write!(out, ",{}", q[i] - b'!')?
            }
            let mut called = -1;
            for (&n, qs) in order.iter().zip(&scores) {
                let q = qs[i] - b'!';
                write!(out, ",{q}")?;
                if n == b {
                    called = i32::from(q)
                }
            }
            writeln!(out, ",{called}")?;
        }
        out.flush()
    };
    write().map_err(|e| exception("org.broadinstitute.hellbender.exceptions.GATKException", e))
}
