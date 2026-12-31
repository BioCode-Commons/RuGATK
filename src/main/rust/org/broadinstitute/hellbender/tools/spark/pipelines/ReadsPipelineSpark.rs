//! Native local ReadsPipelineSpark. Materialize private coordinate-sorted BAMs
//! between stages so the existing native callers can seek into each interval.
use crate::{
    failure::{Failure, HtsResult},
    gatk_spark_tool::run_reads_stage,
    haplotype_caller_engine_native::{run_spark_stage, spark_fields},
    variant_walker::native::{report, user},
};
use rupicard_barclay::argparser::command_line_argument_parser::{
    ArgumentSpec as Spec, CommandLineArgumentParser, ParsedArguments,
};
use std::{ffi::OsString, fs, path::PathBuf, process::ExitCode};

type Field = Spec<'static>;
const BWA: &[Field] = &[
    Spec::new("single-end-alignment", "se", true, false),
    Spec::new("bwa-mem-index-image", "image", false, false),
];
const IO: &[Field] = &[
    Spec::new("use-jdk-inflater", "jdk-inflater", true, false),
    #[cfg(feature = "htsjdk-libdeflate")]
    Spec::new("use-jdk-deflater", "jdk-deflater", true, false),
    Spec::new("bam-partition-size", "", false, false),
    Spec::new("use-nio", "", true, false),
];
fn fields() -> Vec<Field> {
    let mut fields = spark_fields();
    fields.extend([
        Spec::new("align", "", true, false),
        Spec::new("output-bam", "", false, false),
    ]);
    fields.extend(crate::base_recalibrator_spark::ARGUMENTS);
    fields.extend(crate::recalibration_arguments::ARGUMENTS);
    fields.extend(crate::apply_bqsr_unique_arguments::ARGUMENTS);
    fields.extend(crate::mark_duplicates_spark_arguments::ARGUMENTS);
    fields.extend(crate::reads_spark_sink::ARGUMENTS);
    fields.extend_from_slice(BWA);
    fields.extend_from_slice(IO);
    fields.extend(
        crate::read_walker_native::library::ARGUMENTS
            .iter()
            .map(|(spec, _)| *spec),
    );
    let mut seen = std::collections::HashSet::new();
    fields.retain(|f| seen.insert(f.name));
    fields
}

/// Only this invocation owns the scratch directory. User output stays outside.
struct Scratch(PathBuf);
impl Scratch {
    fn new(args: &ParsedArguments<'_>) -> HtsResult<Self> {
        let dir = crate::command_line_program_native::checkedTempPath(args.get("tmp-dir"))?
            .unwrap_or_else(std::env::temp_dir);
        let mut builder = fs::DirBuilder::new();
        #[cfg(unix)]
        {
            use std::os::unix::fs::DirBuilderExt;
            builder.mode(0o700);
        }
        for i in 0..1024 {
            let path = dir.join(format!("rugatk-reads-{}-{i}", std::process::id()));
            match builder.create(&path) {
                Ok(()) => return Ok(Self(path)),
                Err(e) if e.kind() == std::io::ErrorKind::AlreadyExists => continue,
                Err(e) => return Err(user(e)),
            }
        }
        Err(user(
            "Cannot allocate a unique ReadsPipelineSpark directory",
        ))
    }
    fn bam(&self, stem: &str) -> HtsResult<String> {
        self.0
            .join(format!("{stem}.bam"))
            .into_os_string()
            .into_string()
            .map_err(|_| user("Invalid UTF-8 scratch path"))
    }
}
impl Drop for Scratch {
    fn drop(&mut self) {
        if let Err(e) = fs::remove_dir_all(&self.0) {
            eprintln!("Could not remove {} ({e})", self.0.display());
        }
    }
}

#[derive(Default)]
struct Stage(Vec<String>);
impl Stage {
    fn push(&mut self, key: &str, val: &str) {
        self.0.extend([format!("--{key}"), val.to_owned()]);
    }
    fn copy(&mut self, args: &ParsedArguments<'_>, name: &str) {
        for (i, v) in args.values(name).iter().enumerate() {
            if let Some(Some(tag)) = args.tags(name).get(i) {
                self.push(&format!("{name}:{tag}"), v);
            } else {
                self.push(name, v);
            }
        }
    }
    fn take(&mut self, args: &ParsedArguments<'_>, specs: &[Field]) {
        for spec in specs {
            self.copy(args, spec.name);
        }
    }
    fn reads(args: &ParsedArguments<'_>, source: &str, dest: &str) -> Self {
        let mut s = Self::default();
        s.push("input", source);
        s.push("output", dest);
        for name in [
            "reference",
            "verbosity",
            "QUIET",
            "tmp-dir",
            "read-validation-stringency",
            "num-reducers",
            crate::spark_command_line_program::SPARK_PROGRAM_NAME_LONG_NAME,
        ] {
            s.copy(args, name);
        }
        s.take(
            args,
            crate::spark_command_line_argument_collection::ARGUMENTS,
        );
        s.take(args, IO);
        s
    }
    fn traversal(&mut self, args: &ParsedArguments<'_>) {
        for key in [
            "read-index",
            "intervals",
            "exclude-intervals",
            "interval-padding",
            "interval-exclusion-padding",
            "interval-set-rule",
            "interval-merging-rule",
            "disable-sequence-dictionary-validation",
            "read-filter",
            "inverted-read-filter",
            "disable-read-filter",
            "disable-tool-default-read-filters",
            "minimum-mapping-quality",
            "maximum-mapping-quality",
        ] {
            self.copy(args, key);
        }
        for (field, _) in crate::read_walker_native::library::ARGUMENTS.iter() {
            if !crate::read_walker_native::ARGS
                .iter()
                .any(|s| s.name == field.name)
            {
                self.copy(args, field.name);
            }
        }
    }
    fn index(&mut self, bai: bool) {
        self.push(
            "create-output-bam-index",
            if bai { "true" } else { "false" },
        );
        self.push("create-output-bam-splitting-index", "false");
    }
    fn caller(args: &ParsedArguments<'_>, bam: &str) -> Self {
        let mut stage = Self::default();
        stage.push("input", bam);
        // Only the first stage uses user read filters. Keep HC's own default filters.
        for f in spark_fields() {
            if !matches!(
                f.name,
                "input"
                    | "read-index"
                    | "read-filter"
                    | "inverted-read-filter"
                    | "disable-read-filter"
                    | "disable-tool-default-read-filters"
                    | "minimum-mapping-quality"
                    | "maximum-mapping-quality"
            ) {
                stage.copy(args, f.name);
            }
        }
        stage
    }
}

#[cfg(all(feature = "bwa-index", target_os = "linux", target_arch = "x86_64"))]
fn align(raw: &[String]) -> HtsResult<()> {
    use crate::{
        bwa_mem_index_cache::BwaMemIndex,
        bwa_spark::{instanceMain, LocalAlignmentJob},
    };
    struct Align;
    impl LocalAlignmentJob for Align {
        const TOOL: &'static str = "ReadsPipelineSpark";
        const DEFAULT_FILTERS: &'static [&'static str] = &["WellformedReadFilter"];
        fn new(_: &ParsedArguments<'_>) -> HtsResult<Self> {
            Ok(Self)
        }
    }
    instanceMain::<Align>(raw, |image| {
        BwaMemIndex::openPinnedImage(image).map(std::sync::Arc::new)
    })
}
#[cfg(not(all(feature = "bwa-index", target_os = "linux", target_arch = "x86_64")))]
fn align(_: &[String]) -> HtsResult<()> {
    Err(Failure(
        69,
        "ReadsPipelineSpark --align requires a Linux x86_64 bwa-index build".into(),
    ))
}

fn publish_bam(args: &ParsedArguments<'_>, bam: &str, output: &str) -> HtsResult<()> {
    if !output.ends_with(".bam") || output.contains("://") {
        return Err(Failure(
            69,
            "The local pipeline requires a local .bam path for --output-bam".into(),
        ));
    }
    for (suffix, enabled) in [
        ("", true),
        (".bai", args.get("create-output-bam-index") != Some("false")),
        (
            ".sbi",
            args.get("create-output-bam-splitting-index") != Some("false"),
        ),
    ] {
        if enabled {
            let src = format!("{bam}{suffix}");
            let dest = format!("{output}{suffix}");
            fs::copy(src, dest).map_err(user)?;
        }
    }
    Ok(())
}

fn run(args: &ParsedArguments<'_>) -> HtsResult<()> {
    crate::haplotype_caller_spark::validateOptions(args)?;
    if args.values("input").len() != 1 || args.get("sharded-output") == Some("true") {
        return Err(Failure(
            69,
            "The local reads pipeline requires one alignment input and unsharded output".into(),
        ));
    }
    let input = args.get("input").ok_or("Missing input")?;
    let output = args.get("output").ok_or("Missing output")?;
    let bam = args.get("output-bam").filter(|v| *v != "null");
    if bam == Some(input) || bam == Some(output) || input == output {
        return Err(user(
            "Input, BAM output and variant output must use distinct paths",
        ));
    }
    let tmp = Scratch::new(args)?;
    let marked = tmp.bam("marked")?;
    let final_reads = tmp.bam("recalibrated")?;
    let mut mark = if args.get("align") == Some("true") {
        let aligned = tmp.bam("aligned")?;
        let mut bwa = Stage::reads(args, input, &aligned);
        bwa.traversal(args);
        bwa.take(args, BWA);
        bwa.index(false);
        align(&bwa.0)?;
        let mut m = Stage::reads(args, &aligned, &marked);
        m.push("disable-tool-default-read-filters", "true");
        m
    } else {
        let mut m = Stage::reads(args, input, &marked);
        m.traversal(args);
        m
    };
    mark.take(args, &crate::mark_duplicates_spark_arguments::ARGUMENTS);
    mark.index(false);
    run_reads_stage("MarkDuplicatesSpark", &mark.0)?;
    let mut recal = Stage::reads(args, &marked, &final_reads);
    recal.push("disable-tool-default-read-filters", "true");
    recal.take(args, &crate::base_recalibrator_spark::ARGUMENTS);
    recal.take(args, &crate::recalibration_arguments::ARGUMENTS);
    recal.take(args, &crate::apply_bqsr_unique_arguments::ARGUMENTS);
    // Indexed traversal of the private BAM is required even if the final user
    // BAM has indexing disabled. BQSR still adds its mandatory training filters.
    recal.push("create-output-bam-index", "true");
    recal.push(
        "create-output-bam-splitting-index",
        if bam.is_some() && args.get("create-output-bam-splitting-index") != Some("false") {
            "true"
        } else {
            "false"
        },
    );
    recal.copy(args, "splitting-index-granularity");
    run_reads_stage("BQSRPipelineSpark", &recal.0)?;
    if let Some(out) = bam {
        publish_bam(args, &final_reads, out)?;
    }
    run_spark_stage(&Stage::caller(args, &final_reads).0)
}

pub(crate) fn validate_args(raw: &[String]) -> HtsResult<bool> {
    let fields = fields();
    let args = CommandLineArgumentParser::new(&fields)
        .parseArgumentsWithPlugins(raw, |_| Ok(()))
        .map_err(|e| Failure(1, e.message))?;
    if args.get("help") == Some("true") || args.get("version") == Some("true") {
        return Ok(false);
    }
    crate::haplotype_caller_engine_native::validate_caller_options(&args)?;
    crate::mark_duplicates_spark::Options::for_reads_pipeline(&args)?;
    crate::recalibration_arguments::RecalibrationArgumentCollection::new(&args)?;
    crate::apply_bqsr_unique_arguments::ApplyBQSRUniqueArgumentCollection::new(&args)?;
    Ok(true)
}

fn instance_main(raw: &[OsString]) -> HtsResult<()> {
    let argv = raw
        .iter()
        .map(|v| {
            v.to_str()
                .map(str::to_owned)
                .ok_or("Invalid UTF-8 argument")
        })
        .collect::<Result<Vec<_>, _>>()?;
    let fields = fields();
    let parsed = CommandLineArgumentParser::new(&fields)
        .parseArgumentsWithPlugins(&argv, |_| Ok(()))
        .map_err(|e| Failure(1, e.message))?;
    if parsed.get("help") == Some("true") {
        eprintln!("USAGE: ReadsPipelineSpark -I reads.bam -R reference.fasta --known-sites sites.vcf -O calls.vcf [--output-bam reads.bam]");
        eprintln!("Local execution with one input and ordered fast shards. Optional alignment requires bwa-index. Strict, shuffle and sharded output are unavailable.");
        for f in fields {
            eprintln!(
                "  --{}{}",
                f.name,
                if f.required { " (required)" } else { "" }
            );
        }
        return Ok(());
    }
    if parsed.get("version") == Some("true") {
        crate::main_program::printVersionInfo();
        return Ok(());
    }
    run(&parsed)
}
pub(crate) fn run_os(raw: &[OsString]) -> ExitCode {
    report(instance_main(raw))
}

#[cfg(test)]
mod tests {
    use super::*;
    #[test]
    fn parse_once_and_scope_inputs_and_filters() {
        let fields = fields();
        let parser = CommandLineArgumentParser::new(&fields);
        let mut raw="-I source.bam -R ref.fa -O output.vcf -L 20:1-90 -RF MappedReadFilter --output-bam result.bam -ERC GVCF".split_whitespace().map(str::to_string).collect::<Vec<_>>();
        assert!(parser.parseArguments(&raw).is_err());
        raw.extend(["--known-sites", "one.vcf", "--known-sites", "two.vcf"].map(str::to_owned));
        let a = parser.parseArguments(&raw).unwrap();
        assert_eq!(a.values("known-sites").len(), 2);
        let mut mark = Stage::reads(&a, "source.bam", "marked.bam");
        mark.traversal(&a);
        assert!(mark.0.contains(&"MappedReadFilter".into()));
        assert!(!mark.0.contains(&"two.vcf".into()));
        let call = Stage::caller(&a, "internal.bam");
        let hc = spark_fields();
        let c = CommandLineArgumentParser::new(&hc)
            .parseArguments(&call.0)
            .unwrap();
        assert_eq!(c.get("input"), Some("internal.bam"));
        assert_eq!(c.get("emit-ref-confidence"), Some("GVCF"));
        assert_eq!(c.get("intervals"), Some("20:1-90"));
        assert!(!c.has("read-filter"));
        assert!(!c.has("known-sites"));
    }
}
