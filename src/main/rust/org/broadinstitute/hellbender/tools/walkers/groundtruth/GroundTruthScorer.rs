//! GATK 4.7 GroundTruthScorer for flow-space reads with tp/t0 tags.
#![allow(non_snake_case)]
use crate::{
    clipping_op_native::ClippingOp,
    compare_matrix::fixedDigits,
    failure::{Failure, HtsResult},
    feature_data_source_native::variant_track::FeatureDataSource,
    flow_based_argument_collection_native::{doubleArg, integerArg, FlowBasedArgumentCollection},
    flow_based_key_codec::baseArrayToKey,
    flow_based_read_native::{ClippedRead, FlowBasedRead},
    flow_based_read_utils_native::{
        getCycleSkipStatus, getReadGroupInfo, CycleSkipStatus, ReadGroupInfo,
    },
    flow_feature_mapper::FlowFeatureMapper,
    gatk_report_table::GATKReportTable,
    qual_quantizer::log10,
    queryname_sam::{exception, run_cli, sam_error},
    read_clipper_native::ReadClipper,
    read_utils_native::{getReadIndexForReferenceCoordinate, getSoftStart},
    read_walker_native::sam::{sam_specs, traverse_sam},
    reference_context_native::ReferenceContext,
    series_stats_native::SeriesStats,
    variant_walker_base_native::internal,
};
use ruhtsjdk::htsjdk::variant::vcf::VCFReader;
use ruhtsjdk::htsjdk::{
    io::{HtsPath, IOPath},
    samtools::{CigarOperator, SAMRecord},
};
use rupicard_barclay::argparser::command_line_argument_parser::{
    ArgumentSpec as Spec, ParsedArguments,
};
use rupicard_jdk::java::lang::{double, j_str::JStr};
use rupicard_zlib::gzip::GzipWriter;
use std::{
    collections::{BTreeMap, HashMap},
    ffi::OsString,
    fmt::Write as _,
    fs::File,
    io::{self, BufWriter, Write},
    process::ExitCode,
};

const GATK_ERROR: &str = "org.broadinstitute.hellbender.exceptions.GATKException";
pub(crate) enum Csv {
    Plain(BufWriter<File>),
    Gzip(GzipWriter<File>),
}
impl Csv {
    pub(crate) fn new(path: &str) -> io::Result<Self> {
        let file = File::create(path)?;
        if path.ends_with(".gz") {
            Ok(Self::Gzip(GzipWriter::new(file, 6)?))
        } else {
            Ok(Self::Plain(BufWriter::new(file)))
        }
    }
    pub(crate) fn writeLine(&mut self, line: &str) -> HtsResult<()> {
        let out: &mut dyn Write = match self {
            Self::Plain(s) => s,
            Self::Gzip(s) => s,
        };
        writeln!(out, "{line}")
            .map_err(|e| exception(GATK_ERROR, format!("failed to write output record: {e}")))
    }
    pub(crate) fn close(&mut self) -> HtsResult<()> {
        match self {
            Self::Plain(s) => s.flush(),
            Self::Gzip(s) => s.finish(),
        }
        .map_err(internal)
    }
}

pub(crate) struct GroundTruthScorer {
    fbargs: FlowBasedArgumentCollection,
    useSoftclippedBases: bool,
    addMeanCall: bool,
    noOutput: bool,
    cycleLength: usize,
    normalizedScoreThreshold: f64,
    features: Option<FeatureDataSource>,
    reference: Option<ReferenceContext>,
    groups: HashMap<String, ReadGroupInfo>,
    flowRead: FlowBasedRead,
    outputCsv: Csv,
    qualReport: Option<Report>,
    line: String,
    errorProb: Vec<f64>,
    lowestQBaseTP: Vec<i8>,
    genomePriorDB: Option<GenomePriorDB>,
}
impl GroundTruthScorer {
    pub(crate) fn run_os(args: &[OsString]) -> ExitCode {
        let mut options: Vec<_> = FlowBasedArgumentCollection::ARGUMENTS
            .iter()
            .map(|(s, _)| *s)
            .collect();
        options.extend([
            Spec::new("output-csv", "", false, false).required(),
            Spec::new("report-file", "", false, false),
            Spec::new("likelihood-calculation-engine", "", false, false),
            Spec::new("use-softclipped-bases", "", true, false),
            Spec::new("genome-prior", "", false, false),
            Spec::new("features-file", "", false, false),
            Spec::new("normalized-score-threshold", "", false, false),
            Spec::new("add-mean-call", "", true, false),
            Spec::new("gt-no-output", "", true, false),
            Spec::new("omit-zeros-from-report", "", true, false),
            Spec::new("quality-percentiles", "", false, false),
            Spec::new("exclude-zero-flows", "", true, false),
        ]);
        let mut specs = sam_specs(false, &options);
        specs.retain(|s| s.name != "output");
        run_cli(args, &specs, |args| {
            let engine = args
                .get("likelihood-calculation-engine")
                .unwrap_or("PairHMM");
            if !matches!(engine, "PairHMM" | "FlowBased" | "FlowBasedHMM") {
                return Err(Failure(1,format!("Argument likelihood-calculation-engine has a bad value: {engine}. '{engine}' is not a valid value for Implementation. Allowed values are Possible values: {{PairHMM, FlowBased, FlowBasedHMM}} ")));
            }
            // Barclay constructs FeatureDataSource while parsing the argument.
            let features=args.get("features-file").map(|path|FeatureDataSource::new(path,Some("features-file"))
              .map_err(|_|Failure(1,format!("Argument features-file has a bad value: {path}. Failure constructing 'FeatureDataSource' from the string '{path}'.")))).transpose()?;
            let fbargs = FlowBasedArgumentCollection::parse(args)?;
            let threshold = doubleArg(args, "normalized-score-threshold", -0.1)?;
            traverse_sam(
                args,
                &["WellformedReadFilter"],
                |_| {
                    if engine != "FlowBased" {
                        return Err(exception(
                            GATK_ERROR,
                            "must use a flow based likelihood calculation engine",
                        ));
                    }
                    Self::onTraversalStart(args, fbargs, threshold, features)
                },
                Self::apply,
                Self::closeTool,
            )
        })
    }

    fn onTraversalStart(
        args: &ParsedArguments<'_>,
        fbargs: FlowBasedArgumentCollection,
        normalizedScoreThreshold: f64,
        features: Option<FeatureDataSource>,
    ) -> HtsResult<Self> {
        let flag = |k| args.get(k) == Some("true");
        let genomePriorDB = args
            .get("genome-prior")
            .map(GenomePriorDB::new)
            .transpose()?;
        let path = args.get("output-csv").unwrap();
        let mut outputCsv = Csv::new(path)
            .map_err(|_| exception(GATK_ERROR, format!("failed to open csv output: {path}")))?;
        let addMeanCall = flag("add-mean-call");
        Self::emitCsvHeaders(&mut outputCsv, addMeanCall)?;
        let cycleLength = integerArg(args, "flow-order-cycle-length", 4)? as usize;
        Ok(Self {
            fbargs,
            normalizedScoreThreshold,
            addMeanCall,
            genomePriorDB,
            features,
            outputCsv,
            cycleLength,
            useSoftclippedBases: flag("use-softclipped-bases"),
            noOutput: flag("gt-no-output"),
            groups: HashMap::new(),
            flowRead: FlowBasedRead::default(),
            reference: args
                .get("reference")
                .map(ReferenceContext::new)
                .transpose()?,
            qualReport: args.get("report-file").map(|path| Report::new(path, args)),
            line: String::new(),
            errorProb: Vec::new(),
            lowestQBaseTP: Vec::new(),
        })
    }

    fn emitCsvHeaders(out: &mut Csv, mean: bool) -> HtsResult<()> {
        let fields="ReadName,ReadKey,ReadIsReversed,ReadMQ,ReadRQ,GroundTruthKey,ReadSequence,Score,NormalizedScore,ErrorProbability,ReadKeyLength,GroundTruthKeyLength,CycleSkipStatus,Cigar,LowestQBaseTP";
        if mean {
            out.writeLine(&format!("{fields},ReadProbs,ReadMeanCall"))
        } else {
            out.writeLine(fields)
        }
    }

    fn isSoftClipped(read: &SAMRecord) -> HtsResult<bool> {
        let elements = read.getCigar().map_err(sam_error)?.getCigarElements();
        Ok(elements
            .first()
            .is_some_and(|x| x.getOperator() == CigarOperator::S)
            ^ elements
                .last()
                .is_some_and(|x| x.getOperator() == CigarOperator::S))
    }

    fn apply(&mut self, mut read: SAMRecord) -> HtsResult<()> {
        if read.getReadUnmappedFlag() {
            return Ok(());
        }
        let mut start = read.getAlignmentStart();
        let mut end = read.getAlignmentEnd().map_err(sam_error)?;
        let originalCigar = read.getCigarString().unwrap_or("*").to_owned();
        if Self::isSoftClipped(&read)? {
            if self.useSoftclippedBases {
                start = read.getUnclippedStart().map_err(sam_error)?.max(1);
                end = read.getUnclippedEnd().map_err(sam_error)?;
                ClippingOp::applyRevertSoftClippedBases(&mut read)?;
            } else {
                ReadClipper::hardClipSoftClippedBases(&mut read)?;
            }
        }
        let reference = match self.reference.as_mut() {
            Some(r) => r.getBases(read.getReferenceName(), start, end)?,
            None => std::borrow::Cow::Borrowed(&[][..]),
        };
        if let Some(source) = &mut self.features {
            if !Self::filter(source, &read, &reference, start)? {
                return Ok(());
            }
        }
        let info = getReadGroupInfo(
            &mut self.groups,
            &read,
            self.fbargs.flowMatrixMods.as_deref(),
        )?;
        self.flowRead
            .readFullFlowMatrix(&read, info, &self.fbargs)?;
        if reference.is_empty() {
            return Err(exception(
                "java.lang.IllegalArgumentException",
                "Null alleles are not supported",
            ));
        }
        let refKey = baseArrayToKey(&reference, &info.flowOrder)?;
        let flow = self.flowRead.asUnclipped();
        let key = &self.flowRead.key;
        let score = FlowFeatureMapper::computeLikelihoodLocal(
            &flow,
            &refKey,
            refKey.len(),
            info.flowOrder.as_bytes(),
        );
        let normalizedScore = score / key.len() as f64;
        if normalizedScore < self.normalizedScoreThreshold {
            return Ok(());
        }
        let order = &info.flowOrder[..self.cycleLength.min(info.flowOrder.len()).min(key.len())];
        Self::computeErrorProb(
            key,
            &flow,
            info.flowOrder.as_bytes(),
            self.genomePriorDB.as_ref(),
            &mut self.errorProb,
            self.qualReport.as_mut(),
        );
        let state = getCycleSkipStatus(&read, &reference, order)?;
        if state != CycleSkipStatus::CS {
            if let Some(report) = &mut self.qualReport {
                report.addToQualReport(
                    key,
                    &refKey,
                    order.as_bytes(),
                    read.getReadNegativeStrandFlag(),
                    &self.errorProb,
                )?;
            }
        }
        Self::computeLowestQBaseTP(&read, key, &mut self.lowestQBaseTP)?;
        if !self.noOutput {
            Self::emit(
                &mut self.line,
                &read,
                &flow,
                key,
                &refKey,
                score,
                normalizedScore,
                &self.errorProb,
                &self.lowestQBaseTP,
                state,
                &originalCigar,
                self.addMeanCall,
            )?;
            self.outputCsv.writeLine(&self.line)?;
        }
        Ok(())
    }

    fn filter(
        source: &mut FeatureDataSource,
        read: &SAMRecord,
        reference: &[u8],
        windowStart: i32,
    ) -> HtsResult<bool> {
        let start = read.getAlignmentStart();
        let stop = read.getAlignmentEnd().map_err(sam_error)?;
        let softStart = getSoftStart(read)?;
        let bases = read.getReadBases().unwrap_or_default();
        let cigar = read.getCigar().map_err(sam_error)?;
        for vc in source.getValues(read.getReferenceName(), start, stop, 1000)? {
            for coord in vc.getStart()..=vc.getEnd() {
                if coord < start || coord > stop {
                    return Ok(false);
                }
                let Some((index, op)) = getReadIndexForReferenceCoordinate(softStart, cigar, coord)
                else {
                    return Ok(false);
                };
                if !op.consumesReadBases()
                    || bases.get(index as usize) != reference.get((coord - windowStart) as usize)
                {
                    return Ok(false);
                }
            }
        }
        Ok(true)
    }

    fn computeErrorProb(
        key: &[i32],
        read: &ClippedRead<'_>,
        order: &[u8],
        prior: Option<&GenomePriorDB>,
        out: &mut Vec<f64>,
        mut reports: Option<&mut Report>,
    ) {
        out.clear();
        let mut col = vec![0.; read.max_hmer + 1];
        for (flow, &n) in key.iter().enumerate() {
            let mut sum = 0.;
            for (i, p) in col.iter_mut().enumerate() {
                *p = read.getProb(flow, i);
                sum += *p;
            }
            let best = (n as usize).min(read.max_hmer);
            let mut selected = if sum != 0. {
                col[best] / sum
            } else {
                col[best]
            };
            if let Some(freq) = prior.and_then(|db| db.values.get(&order[flow % order.len()])) {
                let mut weighted = 0.;
                for (p, &weight) in col.iter_mut().zip(freq) {
                    if sum != 0. {
                        *p /= sum
                    }
                    *p *= weight as f64;
                    weighted += *p;
                }
                selected = if weighted != 0. {
                    col[best] / weighted
                } else {
                    col[best]
                };
            }
            let error = 1. - selected;
            out.push(error);
            if let Some(r) = reports.as_deref_mut() {
                r.addProb(flow, n, error)
            }
        }
    }

    fn computeLowestQBaseTP(read: &SAMRecord, key: &[i32], out: &mut Vec<i8>) -> HtsResult<()> {
        let tp = read
            .getSignedByteArrayAttribute("tp")
            .map_err(|e| exception(e.className(), e))?
            .ok_or_else(|| exception(GATK_ERROR, "read missing flow matrix attribute: tp"))?
            .toVec();
        let quals = read.getBaseQualities().unwrap_or_default();
        out.clear();
        let mut offset = 0;
        for &run in key {
            let n = run as usize;
            if n == 0 {
                out.push(0);
                continue;
            }
            let mut best = offset;
            for i in offset + 1..offset + n.div_ceil(2) {
                if quals[i] < quals[best] {
                    best = i
                }
            }
            out.push(tp[best] as i8);
            offset += n;
        }
        Ok(())
    }

    fn emit(
        line: &mut String,
        read: &SAMRecord,
        flow: &ClippedRead<'_>,
        key: &[i32],
        refKey: &[i32],
        score: f64,
        normalizedScore: f64,
        errorProb: &[f64],
        lowestQBaseTP: &[i8],
        state: CycleSkipStatus,
        cigar: &str,
        addMeanCall: bool,
    ) -> HtsResult<()> {
        line.clear();
        line.push_str(read.getReadName().unwrap_or("null"));
        Self::writeArray(line, key);
        let rq = read
            .getFloatAttribute("rq")
            .map_err(|e| exception(e.className(), e))?
            .map(double::floatToString)
            .unwrap_or_else(|| "null".to_owned());
        write!(
            line,
            ",{},{},{rq}",
            read.getReadNegativeStrandFlag() as u8,
            read.getMappingQuality()
        )
        .unwrap();
        Self::writeArray(line, refKey);
        let bases =
            std::str::from_utf8(read.getReadBases().unwrap_or_default()).map_err(internal)?;
        write!(
            line,
            ",{bases},{},{},\"",
            double::toString(score),
            double::toString(normalizedScore)
        )
        .unwrap();
        for (i, &p) in errorProb.iter().enumerate() {
            if i != 0 {
                line.push(',')
            }
            Self::doubleFormat(line, p)
        }
        write!(
            line,
            "\",{},{},{},{cigar}",
            key.len(),
            refKey.len(),
            state.name()
        )
        .unwrap();
        Self::writeArray(line, lowestQBaseTP);
        if addMeanCall {
            Self::collectReadProbs(line, flow, key.len())
        }
        Ok(())
    }

    fn writeArray<T: std::fmt::Display>(line: &mut String, values: &[T]) {
        line.push_str(",\"");
        for (i, v) in values.iter().enumerate() {
            if i != 0 {
                line.push(',')
            }
            write!(line, "{v}").unwrap();
        }
        line.push('"')
    }

    // DecimalFormat("0.0#####") retains at least one decimal and uses HALF_EVEN.
    fn doubleFormat(line: &mut String, value: f64) {
        write!(line, "{value:.6}").unwrap();
        while line.ends_with('0') && !line.ends_with(".0") {
            line.pop();
        }
    }

    fn collectReadProbs(line: &mut String, read: &ClippedRead<'_>, keyLength: usize) {
        let mut means = Vec::with_capacity(keyLength);
        line.push_str(",\"");
        for flow in 0..keyLength {
            let (mut mc, mut mc_sum) = (0., 0usize);
            for hmer in 0..=read.max_hmer {
                let p = read.getProb(flow, hmer);
                mc += p * hmer as f64;
                mc_sum += hmer;
                if flow != 0 || hmer != 0 {
                    line.push(',')
                }
                Self::doubleFormat(line, p);
            }
            means.push(mc / mc_sum as f64);
        }
        line.push_str("\",\"");
        for (i, &mean) in means.iter().enumerate() {
            if i != 0 {
                line.push(',')
            }
            Self::doubleFormat(line, mean)
        }
        line.push('"');
    }

    fn closeTool(&mut self) -> HtsResult<()> {
        if let Some(mut src) = self.features.take() {
            src.reader.close().map_err(internal)?
        }
        if let Some(reference) = self.reference.take() {
            reference.close()?
        }
        self.outputCsv.close()?;
        if let Some(report) = self.qualReport.take() {
            report.write()?
        }
        Ok(())
    }
}

struct GenomePriorDB {
    values: HashMap<u8, Vec<i64>>,
}
impl GenomePriorDB {
    fn new(path: &str) -> HtsResult<Self> {
        let io = HtsPath::new(path).map_err(internal)?;
        let file = std::fs::read_to_string(io.toPath().map_err(internal)?).map_err(|_| {
            exception(
                "java.lang.RuntimeException",
                format!(
                    "Could not create open input stream for {path} (as URI {})",
                    io.getURIString()
                ),
            )
        })?;
        let mut values = HashMap::new();
        for row in file.lines() {
            let cells = row
                .split(',')
                .map(|s| s.trim_matches('"'))
                .collect::<Vec<_>>();
            let base = *cells[0].as_bytes().first().ok_or_else(|| {
                exception(
                    "java.lang.ArrayIndexOutOfBoundsException",
                    "Index 0 out of bounds for length 0",
                )
            })?;
            let mut freq = Vec::with_capacity(101);
            for i in 0usize..=100 {
                // In the original CSV hmer lengths 0 and 1 both use column 1.
                let idx = i.max(1);
                let s = cells.get(idx).ok_or_else(|| {
                    exception(
                        "java.lang.ArrayIndexOutOfBoundsException",
                        format!("Index {idx} out of bounds for length {}", cells.len()),
                    )
                })?;
                freq.push(s.parse::<i64>().map_err(|_| {
                    exception(
                        "java.lang.NumberFormatException",
                        format!("For input string: \"{s}\""),
                    )
                })?);
            }
            values.insert(base, freq);
        }
        Ok(Self { values })
    }
}

#[derive(Clone, Copy, Default)]
struct QualBin {
    count: u64,
    errors: u64,
}
impl QualBin {
    fn add(&mut self, same: bool) {
        self.count += 1;
        self.errors += u64::from(!same)
    }
    fn getErrorRate(&self) -> f64 {
        if self.count == 0 {
            0.
        } else {
            self.errors as f64 / self.count as f64
        }
    }
}
struct Report {
    path: String,
    omit: bool,
    excludeZero: bool,
    qualityPercentiles: String,
    series: Vec<SeriesStats>,
    qual: Vec<QualBin>,
    hmer: Vec<QualBin>,
    detail: BTreeMap<(usize, usize, usize, usize), u64>,
}
impl Report {
    fn new(path: &str, args: &ParsedArguments<'_>) -> Self {
        let mut detail = BTreeMap::new();
        detail.insert((0, 0, 0, 0), 0);
        Self {
            path: path.to_owned(),
            omit: args.get("omit-zeros-from-report") == Some("true"),
            excludeZero: args.get("exclude-zero-flows") == Some("true"),
            qualityPercentiles: args
                .get("quality-percentiles")
                .unwrap_or("10,25,50,75,90")
                .to_owned(),
            series: Vec::new(),
            qual: vec![QualBin::default(); 61],
            hmer: vec![QualBin::default(); 61 * 101],
            detail,
        }
    }
    fn addProb(&mut self, flow: usize, n: i32, error: f64) {
        if n == 0 && self.excludeZero {
            return;
        }
        if flow >= self.series.len() {
            self.series.resize_with(flow + 1, SeriesStats::default)
        }
        self.series[flow].add(-10.0 * log10(error));
    }
    fn addToQualReport(
        &mut self,
        key: &[i32],
        refKey: &[i32],
        order: &[u8],
        reverse: bool,
        errors: &[f64],
    ) -> HtsResult<()> {
        if key.len() != refKey.len() {
            return Ok(());
        }
        for (i, (&n, &truth)) in key.iter().zip(refKey).enumerate() {
            let prob = fixedDigits(errors[i], 7).parse::<f64>().map_err(internal)?;
            let q = (-10. * log10(prob)).ceil() as i32;
            if q >= 61 {
                continue;
            }
            let q = q as usize;
            let h = (n as usize).min(100);
            let diff = n - truth;
            let d = if diff >= 0 { diff * 2 } else { -diff * 2 - 1 }.min(201) as usize;
            let b = order[i % order.len()];
            let b = if reverse {
                match b {
                    b'A' => b'T',
                    b'G' => b'C',
                    b'C' => b'G',
                    b'T' => b'A',
                    _ => b,
                }
            } else {
                b
            };
            let base = b"TGCA".iter().position(|&x| x == b).ok_or_else(|| {
                exception(
                    "java.lang.ArrayIndexOutOfBoundsException",
                    "Index -1 out of bounds for length 4",
                )
            })?;
            self.qual[q].add(n == truth);
            self.hmer[q * 101 + h].add(n == truth);
            *self.detail.entry((q, h, d, base)).or_default() += 1;
        }
        Ok(())
    }

    fn write(self) -> HtsResult<()> {
        let mut columns = vec![
            ("flow", "%d"),
            ("count", "%d"),
            ("min", "%f"),
            ("max", "%f"),
            ("mean", "%f"),
            ("median", "%f"),
            ("std", "%f"),
        ];
        let mut percentileValues = Vec::new();
        let mut names = Vec::new();
        for raw in self.qualityPercentiles.trim_end_matches(',').split(',') {
            names.push(format!("p{raw}"));
            if !self.series.is_empty() {
                let val = double::parseDouble(&JStr::from(raw)).map_err(|_| {
                    exception(
                        "java.lang.NumberFormatException",
                        format!("For input string: \"{raw}\""),
                    )
                })?;
                percentileValues.push(val);
            }
        }
        columns.extend(names.iter().map(|s| (s.as_str(), "%f")));
        let mut stats =
            GATKReportTable::new("PhredBinAccumulator", "PhredBinAccumulator", &columns);
        let f = |v| fixedDigits(v, 6);
        for (i, s) in self.series.iter().enumerate() {
            let mut row = vec![
                i.to_string(),
                s.getCount().to_string(),
                f(s.getMin()),
                f(s.getMax()),
                f(s.getMean()),
                f(s.getMedian()),
                f(s.getStd()),
            ];
            row.extend(percentileValues.iter().map(|&q| f(s.getPercentile(q))));
            stats.addRow(row);
        }
        let mut qual = GATKReportTable::new(
            "qualReport",
            "error rate per qual",
            &[
                ("qual", "%d"),
                ("count", "%d"),
                ("error", "%f"),
                ("phred", "%d"),
            ],
        );
        for (q, b) in self.qual.iter().enumerate() {
            if self.omit && q != 0 && b.count == 0 {
                continue;
            }
            let rate = b.getErrorRate();
            let phredRate = if rate == 0. && b.count != 0 {
                0.003
            } else {
                rate
            };
            let phred = if phredRate != 0. {
                (-10. * log10(phredRate)).ceil() as i32
            } else {
                0
            };
            qual.addRow(vec![
                q.to_string(),
                b.count.to_string(),
                f(rate),
                phred.to_string(),
            ]);
        }
        let mut hmer = GATKReportTable::new(
            "qual_hmerReport",
            "error rate per qual by hmer",
            &[
                ("qual", "%d"),
                ("hmer", "%d"),
                ("count", "%d"),
                ("error", "%f"),
            ],
        );
        for (i, b) in self.hmer.iter().enumerate() {
            if self.omit && i != 0 && b.count == 0 {
                continue;
            }
            hmer.addRow(vec![
                (i / 101).to_string(),
                (i % 101).to_string(),
                b.count.to_string(),
                f(b.getErrorRate()),
            ]);
        }
        let mut out = BufWriter::new(File::create(&self.path).map_err(internal)?);
        writeln!(out, "#:GATKReport.v1.1:4").map_err(internal)?;
        stats.write(&mut out).map_err(internal)?;
        qual.write(&mut out).map_err(internal)?;
        hmer.write(&mut out).map_err(internal)?;
        self.writeDeviationReport(&mut out).map_err(internal)?;
        out.flush().map_err(internal)
    }
    fn binToDeviation(bin: usize) -> String {
        if bin == 0 {
            "0".to_owned()
        } else if bin % 2 == 0 {
            format!("+{}", bin / 2)
        } else {
            format!("-{}", (bin + 1) / 2)
        }
    }
    fn writeDeviationReport(&self, out: &mut impl Write) -> io::Result<()> {
        let dev: Vec<_> = (0..202).map(Self::binToDeviation).collect();
        let bases = b"TGCA";
        if self.omit {
            let mut tbl = GATKReportTable::new(
                "qual_hmer_deviation_base_Report",
                "error rate per qual by hmer and deviation",
                &[
                    ("qual", "%d"),
                    ("hmer", "%d"),
                    ("deviation", "%s"),
                    ("base", "%s"),
                    ("count", "%d"),
                ],
            );
            for (&(q, h, d, b), &count) in &self.detail {
                tbl.addRow(vec![
                    q.to_string(),
                    h.to_string(),
                    dev[d].clone(),
                    (bases[b] as char).to_string(),
                    count.to_string(),
                ]);
            }
            return tbl.write(out);
        }
        // The dense table has nearly five million rows. Its fixed order and column widths
        // allow streaming without allocating a String object for every cell.
        let width = self
            .detail
            .values()
            .max()
            .copied()
            .unwrap_or_default()
            .to_string()
            .len()
            .max(5);
        writeln!(out, "#:GATKTable:5:{}:%d:%d:%s:%s:%d:;", 61 * 101 * 202 * 4)?;
        writeln!(
            out,
            "#:GATKTable:qual_hmer_deviation_base_Report:error rate per qual by hmer and deviation"
        )?;
        writeln!(out, "qual  hmer  deviation  base  {:<width$}", "count")?;
        let mut next = self.detail.iter().peekable();
        for q in 0..61 {
            for h in 0..101 {
                for (d, deviation) in dev.iter().enumerate() {
                    for (b, &base) in bases.iter().enumerate() {
                        let count = next
                            .next_if(|&(&idx, _)| idx == (q, h, d, b))
                            .map(|(_, &v)| v)
                            .unwrap_or_default();
                        writeln!(
                            out,
                            "{q:>4}  {h:>4}  {deviation:>9}  {:<4}  {count:>width$}",
                            base as char
                        )?;
                    }
                }
            }
        }
        writeln!(out)
    }
}
