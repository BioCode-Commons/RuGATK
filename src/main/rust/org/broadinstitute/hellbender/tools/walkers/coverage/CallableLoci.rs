//! Classification and BED layout of CallableLoci.java.
#![allow(non_snake_case, non_camel_case_types)]
use crate::{
    base_utils::isNBase,
    copy_number_argument_validation_utils::integer,
    failure::{Failure, HtsResult},
    locus_walker_context::LocusWalkerContext,
    locus_walker_contexts::LocusWalker,
    queryname_sam::exception,
    variant_walker::native::user,
};
use ruhtsjdk::htsjdk::{io::{HtsPath, IOPath}, samtools::SAMFileHeader};
use rupicard_barclay::argparser::command_line_argument_parser::{
    ArgumentSpec as Spec, ParsedArguments,
};
use rupicard_jdk::java::lang::{double::parseDouble, j_str::JStr};
use std::{ffi::OsStr, fs::File, io::{self, BufWriter, Write}, process::ExitCode};

#[derive(Clone, Copy, PartialEq)]
enum OutputFormat {
    BED,
    STATE_PER_BASE,
}

#[derive(Debug, Clone, Copy, PartialEq)]
enum State {
    REF_N,
    CALLABLE,
    NO_COVERAGE,
    LOW_COVERAGE,
    EXCESSIVE_COVERAGE,
    POOR_MAPPING_QUALITY,
}

const STATES: [State; 6] = [
    State::REF_N, State::CALLABLE, State::NO_COVERAGE, State::LOW_COVERAGE,
    State::EXCESSIVE_COVERAGE, State::POOR_MAPPING_QUALITY,
];

#[derive(Default)]
struct StateCounter([i64; 6]);

impl StateCounter {
    fn increment(&mut self, state: State) {
        self.0[state as usize] += 1;
    }

    fn getCount(&self, state: State) -> i64 {
        self.0[state as usize]
    }
}

struct BaseState {
    contig: String,
    start: i32,
    end: i32,
    state: State,
}

impl BaseState {
    fn updateInterval(&mut self, end: i32) {
        self.end = end;
    }

    fn toBedString(&self, out: &mut impl Write) -> io::Result<()> {
        writeln!(out, "{}\t{}\t{}\t{:?}", self.contig, self.start - 1, self.end, self.state)
    }
}

struct CallableLoci {
    maxLowMAPQ: i32,
    minMappingQuality: i32,
    minBaseQuality: i32,
    minDepth: i32,
    maxDepth: Option<i32>,
    minDepthLowMAPQ: i32,
    maxLowMAPQFraction: f64,
    outputFormat: OutputFormat,
    outputStream: BufWriter<File>,
    summaryStream: BufWriter<File>,
    currentState: Option<BaseState>,
    stateCounter: StateCounter,
}

fn getOutputStream(raw: &str) -> HtsResult<BufWriter<File>> {
    let path = HtsPath::new(raw).map_err(user)?;
    let file = File::create(path.toPath().map_err(user)?).map_err(|_| {
        exception("java.lang.RuntimeException",
            format!("Could not open output stream for {raw} (as URI {})", path.getURI()))
    })?;
    Ok(BufWriter::new(file))
}

fn writing(reason: &str) -> Failure {
    exception("org.broadinstitute.hellbender.exceptions.GATKException", reason)
}

impl CallableLoci {
    fn getCurrentState(&self, context: &LocusWalkerContext) -> HtsResult<State> {
        if isNBase(context.getReferenceContext().ok_or("Missing reference")?) {
            return Ok(State::REF_N);
        }
        let rows = context.getAlignmentContext();
        let rawDepth = rows.len() as i32;
        if rawDepth == 0 {
            return Ok(State::NO_COVERAGE);
        }
        let mut QCDepth = 0;
        let mut lowMAPQDepth = 0;
        for e in rows {
            let mapq = i32::from(e.mappingQuality);
            if mapq <= self.maxLowMAPQ {
                lowMAPQDepth += 1;
            }
            if mapq >= self.minMappingQuality &&
                (i32::from(e.quality as i8) >= self.minBaseQuality || e.deletion)
            {
                QCDepth += 1;
            }
        }
        Ok(if rawDepth >= self.minDepthLowMAPQ &&
            f64::from(lowMAPQDepth) / f64::from(rawDepth) >= self.maxLowMAPQFraction
        {
            State::POOR_MAPPING_QUALITY
        } else if QCDepth < self.minDepth {
            State::LOW_COVERAGE
        } else if self.maxDepth.is_some_and(|max| rawDepth >= max) {
            State::EXCESSIVE_COVERAGE
        } else {
            State::CALLABLE
        })
    }
}

impl LocusWalker for CallableLoci {
    const REQUIRES_REFERENCE: bool = true;
    const EMIT_EMPTY_LOCI: bool = true;
    const INCLUDE_NS: bool = true;
    const ARGUMENTS: &'static [Spec<'static>] = &[
        Spec::new("summary", "", false, false).required(),
        Spec::new("max-low-mapq", "mlmq", false, false),
        Spec::new("min-mapping-quality", "mmq", false, false),
        Spec::new("min-base-quality", "mbq", false, false),
        Spec::new("min-depth", "min-depth", false, false),
        Spec::new("max-depth", "max-depth", false, false),
        Spec::new("min-depth-for-low-mapq", "mdflmq", false, false),
        Spec::new("max-fraction-of-reads-with-low-mapq", "frlmq", false, false),
        Spec::new("format", "format", false, false),
    ];

    fn getDefaultReadFilters() -> &'static [&'static str] {
        &[
            "GoodCigarReadFilter", "NotDuplicateReadFilter", "PassesVendorQualityCheckReadFilter",
            "WellformedReadFilter", "PrimaryLineReadFilter", "MappedReadFilter",
        ]
    }

    fn needsReadNames(_args: &ParsedArguments) -> bool {
        false
    }

    fn validateHeader(header: &SAMFileHeader) -> HtsResult<()> {
        let mut samples = Vec::new();
        for rg in header.getReadGroups() {
            let name = rg.getSample().unwrap_or("null");
            if !samples.contains(&name) {
                samples.push(name);
            }
        }
        if samples.len() != 1 {
            return Err(user(format!(
                "Bad input: CallableLoci only works for a single sample.  Found {} samples ({}).",
                samples.len(), samples.join(", ")
            )));
        }
        Ok(())
    }

    fn onTraversalStart(
        args: &ParsedArguments,
        _header: &ruhtsjdk::htsjdk::samtools::SAMFileHeader,
        _dictionary: &ruhtsjdk::htsjdk::samtools::SAMSequenceDictionary,
    ) -> HtsResult<Self> {
        let quality = |name: &str, default: i32| {
            let n = integer(args, name, default)?;
            if !(0..=255).contains(&n) {
                return Err(Failure(1, format!(
                    "Argument {name} has a bad value: {n}. allowed range [0, 255]."
                )));
            }
            Ok(n)
        };
        let maxLowMAPQ = quality("max-low-mapq", 1)?;
        let minMappingQuality = quality("min-mapping-quality", 10)?;
        let minBaseQuality = quality("min-base-quality", 20)?;
        let minDepth = integer(args, "min-depth", 4)?;
        if minDepth < 0 {
            return Err(Failure(1, format!(
                "Argument min-depth has a bad value: {minDepth}. minimum allowed value 0"
            )));
        }
        let maxDepth = args.get("max-depth").map(|_| integer(args, "max-depth", 0)).transpose()?;
        let minDepthLowMAPQ = integer(args, "min-depth-for-low-mapq", 10)?;
        let key = "max-fraction-of-reads-with-low-mapq";
        let maxLowMAPQFraction = if let Some(raw) = args.get(key) {
            parseDouble(&JStr::from(raw)).map_err(|_| Failure(1, format!(
                "Argument {key} has a bad value: {raw}. Failure constructing 'Double' from the string '{raw}'."
            )))?
        } else {
            0.1
        };
        let outputFormat = match args.get("format").unwrap_or("BED") {
            "BED" => OutputFormat::BED,
            "STATE_PER_BASE" => OutputFormat::STATE_PER_BASE,
            raw => return Err(Failure(1, format!(
                "Argument format has a bad value: {raw}. '{raw}' is not a valid value for OutputFormat. Allowed values are Possible values: {{BED, STATE_PER_BASE}} "
            ))),
        };
        if args.get("verbosity") != Some("ERROR") {
            use crate::tool_status::{warnOnToolStatus, ToolStatus};
            warnOnToolStatus("CallableLoci", ToolStatus::Experimental);
        }
        Ok(Self {
            maxLowMAPQ, minMappingQuality, minBaseQuality, minDepth, maxDepth,
            minDepthLowMAPQ, maxLowMAPQFraction, outputFormat,
            outputStream: getOutputStream(args.get("output").ok_or("Missing output")?)?,
            summaryStream: getOutputStream(args.get("summary").ok_or("Missing summary")?)?,
            currentState: None, stateCounter: StateCounter::default(),
        })
    }

    fn apply(&mut self, context: LocusWalkerContext) -> HtsResult<()> {
        let state = self.getCurrentState(&context)?;
        self.stateCounter.increment(state);
        let start = context.start;
        let fail = |_| writing("Error writing to output stream");
        if self.outputFormat == OutputFormat::STATE_PER_BASE {
            return writeln!(self.outputStream, "{}\t{}\t{}\t{:?}",
                context.contig, start - 1, start, state).map_err(fail);
        }
        if let Some(current) = &mut self.currentState {
            // Match the upstream adjacency test, which uses position and state.
            if start == current.end.wrapping_add(1) && current.state == state {
                current.updateInterval(start);
                return Ok(());
            }
            current.toBedString(&mut self.outputStream).map_err(fail)?;
        }
        self.currentState = Some(BaseState {
            contig: context.contig.to_owned(), start, end: start, state,
        });
        Ok(())
    }

    fn onTraversalSuccess(&mut self) -> HtsResult<()> {
        let fail = |_| writing("Error writing to summary stream");
        if let Some(current) = &self.currentState {
            current.toBedString(&mut self.outputStream).map_err(fail)?;
        }
        writeln!(self.summaryStream, "{:>30} nBases", "state").map_err(fail)?;
        for state in STATES {
            writeln!(self.summaryStream, "{:>30} {}",
                format!("{state:?}"), self.stateCounter.getCount(state)).map_err(fail)?;
        }
        Ok(())
    }

    fn closeTool(mut self) -> HtsResult<()> {
        self.outputStream.flush().and_then(|_| self.summaryStream.flush())
            .map_err(|_| writing("Error closing output streams"))
    }
}

pub fn run_os(args: &[impl AsRef<OsStr>]) -> ExitCode {
    CallableLoci::run_os(args)
}
