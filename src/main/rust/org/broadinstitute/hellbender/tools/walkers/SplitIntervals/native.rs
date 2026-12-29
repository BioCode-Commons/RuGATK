//! Scatter dictionary-ordered intervals with the five Picard policies.
#![allow(non_snake_case)]
use crate::{
    command_line_program_native::withVerbosity,
    failure::{Failure, HtsResult},
    gatk_tool_native::sequences,
    genome_loc_sorted_set_native::createSetFromSequenceDictionary,
    queryname_sam::{exception, run_cli_with_usage},
    read_walker_native::ReadsPathDataSource,
    reference_context_native::ReferenceContext,
    required_interval_argument_collection::resolveIntervals,
    sequence_dictionary_utils::validateDictionaries,
    simple_interval::SimpleInterval,
    update_vcf_sequence_dictionary_native::getMasterSequenceDictionary,
    variant_walker::native::user,
    variant_walker_base_native::{enabled, internal},
};
use ruhtsjdk::htsjdk::{
    io::{HtsPath, IOPath},
    samtools::{util::{Interval, IntervalList}, SAMSequenceDictionary},
};
use rupicard_barclay::argparser::command_line_argument_parser::{
    ArgumentSpec as Spec, ParsedArguments,
};
use rupicard_core::picard::util::interval_list::{
    interval_list_scatter::IntervalListScatter, interval_list_scatter_mode::IntervalListScatterMode,
};
use rupicard_jdk::java::lang::{integer::parseInt, j_str::JStr};
use std::{collections::BTreeMap, ffi::OsStr, path::Path, process::ExitCode};

const MISSING_DICTIONARY: &str = concat!(
    "We require a sequence dictionary from a reference, a source of reads, or a source of variants to process intervals.  ",
    "Since reference and reads files generally contain sequence dictionaries, this error most commonly occurs ",
    "for VariantWalkers that do not require a reference or reads.  You can fix the problem by passing a reference file with a sequence dictionary ",
    "via the -R argument or you can run the tool UpdateVCFSequenceDictionary on your vcf."
);
const MODES: &[&str] = &[
    "INTERVAL_SUBDIVISION",
    "BALANCING_WITHOUT_INTERVAL_SUBDIVISION",
    "BALANCING_WITHOUT_INTERVAL_SUBDIVISION_WITH_OVERFLOW",
    "INTERVAL_COUNT",
    "INTERVAL_COUNT_WITH_DISTRIBUTED_REMAINDER",
];
const OPTIONS: &[Spec<'static>] = &[
    Spec::new("help", "h", true, true),
    Spec::new("output", "O", false, false).required(),
    Spec::new("scatter-count", "scatter", false, false),
    Spec::new("min-contig-size", "", false, false),
    Spec::new("subdivision-mode", "mode", false, false),
    Spec::new("interval-file-prefix", "", false, false),
    Spec::new("extension", "", false, false),
    Spec::new("interval-file-num-digits", "", false, false),
    Spec::new("dont-mix-contigs", "", true, false),
    Spec::new("reference", "R", false, false).taggable(),
    Spec::new("input", "I", false, true).taggable(),
    Spec::new("read-index", "read-index", false, true),
    Spec::new("disable-bam-index-caching", "DBIC", true, false),
    Spec::new("read-validation-stringency", "VS", false, false),
    Spec::new("sequence-dictionary", "", false, false).taggable(),
    Spec::new("disable-sequence-dictionary-validation", "", true, false),
    Spec::new("intervals", "L", false, true).suppress_file_expansion(),
    Spec::new("exclude-intervals", "XL", false, true).suppress_file_expansion(),
    Spec::new("interval-set-rule", "isr", false, false),
    Spec::new("interval-padding", "ip", false, false),
    Spec::new("interval-exclusion-padding", "ixp", false, false),
    Spec::new("interval-merging-rule", "imr", false, false),
    Spec::new("tmp-dir", "", false, false).taggable(),
    Spec::new("QUIET", "", true, false),
    Spec::new("verbosity", "", false, false),
    Spec::new("use-jdk-deflater", "jdk-deflater", true, false),
    Spec::new("use-jdk-inflater", "jdk-inflater", true, false),
];

struct SplitIntervals<'a> {
    outputDir: Option<&'a Path>,
    scatterCount: i32,
    minContigSize: i32,
    subdivisionMode: IntervalListScatterMode,
    prefix: &'a str,
    extension: &'a str,
    numDigits: i32,
    dontMixContigs: bool,
}

impl<'a> SplitIntervals<'a> {
    fn new(args: &'a ParsedArguments<'_>) -> HtsResult<Self> {
        let number = |key: &str, fallback| {
            args.get(key).map_or(Ok(fallback), |raw| parseInt(&JStr::from(raw))
                .map_err(|_| Failure(1, format!(
                    "Argument {key} has a bad value: {raw}. Failure constructing 'Integer' from the string '{raw}'."
                ))))
        };
        let scatterCount = number("scatter-count", 1)?;
        let minContigSize = number("min-contig-size", 0)?;
        let mode = args.get("subdivision-mode").unwrap_or(MODES[0]);
        let subdivisionMode = IntervalListScatterMode::parse(mode).map_err(|_| {
            let choices = MODES.iter().map(|item| {
                let known = IntervalListScatterMode::parse(item).expect("Picard mode");
                format!("{item} ({})", known.getHelpDoc())
            }).collect::<Vec<_>>().join("\n");
            Failure(1, format!("Argument subdivision-mode has a bad value: {mode}. '{mode}' is not a valid value for IntervalListScatterMode. Allowed values are {choices}"))
        })?;
        let numDigits = number("interval-file-num-digits", 4)?;
        if numDigits < 1 {
            return Err(Failure(1, format!("Argument interval-file-num-digits has a bad value: {numDigits}. minimum allowed value 1")));
        }
        Ok(Self {
            outputDir: args.get("output").filter(|&s| s != "null").map(Path::new),
            scatterCount, minContigSize, subdivisionMode,
            prefix: args.get("interval-file-prefix").unwrap_or(""),
            extension: args.get("extension").unwrap_or("-scattered.interval_list"),
            numDigits,
            dontMixContigs: enabled(args, "dont-mix-contigs", false),
        })
    }

    fn onTraversalStart(
        &self,
        dictionary: Option<&SAMSequenceDictionary>,
        userIntervals: Option<Vec<SimpleInterval>>,
    ) -> HtsResult<()> {
        if self.scatterCount < 1 {
            return Err(exception("java.lang.IllegalArgumentException", "scatter-count must be > 0."));
        }
        // An explicit null clears the File. The original checks scatterCount
        // before invoking exists() on that field.
        let outputDir = self.outputDir.ok_or_else(|| exception(
            "java.lang.NullPointerException",
            r#"Cannot invoke "java.io.File.exists()" because "this.outputDir" is null"#,
        ))?;
        if !outputDir.exists() && std::fs::create_dir(outputDir).is_err() {
            let path = std::path::absolute(outputDir).map_err(internal)?;
            return Err(exception("htsjdk.samtools.util.RuntimeIOException",
                format!("Unable to create directory: {}", path.display())));
        }
        let dictionary = dictionary.ok_or_else(|| Failure(1, "Failed to load reference dictionary".into()))?;
        let intervals = if let Some(intervals) = userIntervals {
            intervals
        } else {
            let mut all = createSetFromSequenceDictionary(dictionary)?;
            all.retain(|interval| interval.getEnd() >= self.minContigSize);
            all
        };
        let mut input = IntervalList::withDictionary(dictionary.clone());
        input.addall(intervals.iter().map(|loc| {
            Interval::new(loc.getContig(), loc.getStart(), loc.getEnd())
        })).map_err(internal)?;
        let scatterer = self.subdivisionMode.make();
        let source = IntervalListScatter::new(scatterer.as_ref(), &input, self.scatterCount)
            .map_err(internal)?;
        let mut iter = source.iterator().map_err(internal)?;
        let mut scattered = Vec::new();
        while iter.hasNext() {
            let part = iter.next().map_err(internal)?;
            if self.dontMixContigs {
                let mut groups = BTreeMap::new();
                for interval in part.getIntervals() {
                    let key = dictionary.getSequenceIndex(interval.getContig());
                    groups.entry(key).or_insert_with(|| IntervalList::withDictionary(dictionary.clone()))
                        .add(interval.clone()).map_err(internal)?;
                }
                scattered.extend(groups.into_values());
            } else {
                scattered.push(part);
            }
        }
        // The Java width uses the requested scatter count, even if a policy
        // yields fewer lists or dontMixContigs adds further parts.
        let width = (self.scatterCount - 1).to_string().len().max(self.numDigits as usize);
        for (n, list) in scattered.iter().enumerate() {
            let name = format!("{}{n:0width$}{}", self.prefix, self.extension);
            let output = outputDir.join(name.trim_start_matches('/'));
            list.write(output).map_err(|e| exception("htsjdk.samtools.util.RuntimeIOException", e))?;
        }
        Ok(())
    }
}

fn execute(args: &ParsedArguments<'_>) -> HtsResult<()> {
    let tool = SplitIntervals::new(args)?;
    if let Some(raw) = args.get("read-validation-stringency")
        .filter(|v| !matches!(*v, "STRICT" | "LENIENT" | "SILENT")) {
        return Err(Failure(1, format!("Argument read-validation-stringency has a bad value: {raw}. '{raw}' is not a valid value for ValidationStringency. Allowed values are Possible values: {{STRICT, LENIENT, SILENT}} ")));
    }
    let master = args.get("sequence-dictionary").map(getMasterSequenceDictionary).transpose()?;
    let reference = args.get("reference").map(HtsPath::new).transpose().map_err(user)?;
    let refPath = reference.as_ref().map(IOPath::toPath).transpose().map_err(user)?;
    let source = refPath.map(ReferenceContext::new).transpose()?;
    let reference = source.as_ref().map(ReferenceContext::getSequenceDictionary).transpose()?;
    let input = args.has("input").then(|| ReadsPathDataSource::new(args, refPath)).transpose()?;
    let reads = input.as_ref().map(|s| s.getHeader().getSequenceDictionary());
    let dictionary = master.as_ref().or(reference).or(reads);
    let intervals = if args.has("intervals") || args.has("exclude-intervals") {
        let specs = args.values("intervals").iter().map(String::as_str).collect::<Vec<_>>();
        Some(resolveIntervals(&specs, args, dictionary.ok_or_else(|| user(MISSING_DICTIONARY))?)?)
    } else {
        None
    };
    if !enabled(args, "disable-sequence-dictionary-validation", false) {
        let cram = input.as_ref().is_some_and(|s| s.has_cram);
        if let Some(master) = &master {
            let selected = sequences(master)?;
            for (name, other) in [("reads", reads), ("reference", reference)] {
                if let Some(other) = other {
                    validateDictionaries("master sequence dictionary", &selected, name, &sequences(other)?, cram)?;
                }
            }
        }
        if let (Some(reference), Some(reads)) = (reference, reads) {
            validateDictionaries("reference", &sequences(reference)?, "reads", &sequences(reads)?, cram)?;
        }
    }
    let result = tool.onTraversalStart(dictionary, intervals);
    let close = source.map(ReferenceContext::close).transpose();
    result?;
    close?;
    Ok(())
}

pub fn run_os(args: &[impl AsRef<OsStr>]) -> ExitCode {
    run_cli_with_usage(
        args, OPTIONS, crate::gkl_bgzf::Level::Writer,
        Some(crate::main_program::ToolUsage::SplitIntervals), |_| Ok(()),
        |parsed, _, ()| withVerbosity(parsed.get("verbosity"), || execute(parsed)),
    )
}
