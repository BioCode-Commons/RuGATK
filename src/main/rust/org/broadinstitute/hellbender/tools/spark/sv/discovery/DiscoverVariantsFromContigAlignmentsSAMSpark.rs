//! Read aligned assembly contigs, group their evidence, and write ungenotyped
//! structural variants using the local Spark reader and the native VCF writer.
#![allow(non_snake_case)]
use crate::{
    failure::{Failure, HtsResult},
    sv_annotation_utils::getSampleId,
    sv_discovery_input_metadata::SvDiscoveryInputMetaData,
    sv_vcf_writer::writeVCF,
};
use ruhtsjdk::htsjdk::{samtools::SAMFileHeader, variant::variantcontext::VariantContext};
use std::path::Path;

pub fn getVcfOutputPath(prefixForOutput: &str, headerForReads: &SAMFileHeader) -> HtsResult<String> {
    Ok(format!("{}inv_del_ins.vcf", getOutputPrefix(prefixForOutput, headerForReads)?))
}

fn getOutputPrefix(prefixForOutput: &str, headerForReads: &SAMFileHeader) -> HtsResult<String> {
    let path = Path::new(if prefixForOutput.is_empty() { "." } else { prefixForOutput });
    let separator = if path.exists() {
        if !path.is_dir() {
            return Err(Failure(2, format!("org.broadinstitute.hellbender.exceptions.UserException: Provided prefix for output is pointing to an existing file: {prefixForOutput}")));
        }
        if prefixForOutput.ends_with('/') { "" } else { "/" }
    } else if prefixForOutput.ends_with('/') {
        ""
    } else {
        "_"
    };
    let sampleId = getSampleId(headerForReads)?.unwrap_or("null");
    Ok(format!("{prefixForOutput}{separator}{sampleId}_"))
}

/// Final writeVCF call of runTool, using the dictionary captured by the driver.
pub fn writeAnnotatedVariants<F>(
    svDiscoveryInputMetaData: &SvDiscoveryInputMetaData<'_, '_, F>,
    annotatedVariants: Vec<VariantContext>,
) -> HtsResult<()> {
    let dict = svDiscoveryInputMetaData.getReferenceData().getReferenceSequenceDictionaryBroadcast();
    let mut logger = svDiscoveryInputMetaData.getToolLogger();
    writeVCF(
        annotatedVariants,
        svDiscoveryInputMetaData.getOutputPath(),
        dict,
        svDiscoveryInputMetaData.getDefaultToolVCFHeaderLines().iter().cloned(),
        logger.as_mut().map(|sink| sink as &mut dyn FnMut(&str)),
    )
}

use crate::{
    gatk_spark_tool::GATKSparkTool,
    read_walker_native,
    reference_multi_spark_source::ReferenceMultiSparkSource,
    reference_window_functions::IDENTITY_FUNCTION,
    spark_command_line_program::SparkCommandLineProgram,
    structural_variation_discovery_arguments::DiscoverVariantsFromContigAlignmentsArgumentCollection as Args,
    structural_variation_discovery_pipeline_spark::broadcastCNVCalls,
    sv_aligned_contig_generator::AlignedContigGenerator,
    sv_assembly_contig_alignments_rdd_processor::SAMFormattedContigAlignmentParser,
    sv_contig_chimeric_alignment_interpreter::discoverVariantsFromChimeras,
    sv_discovery_utils::TruthEvaluation,
    variant_walker::native::{report, user},
};
use ruhtsjdk::htsjdk::io::HtsPath;
use rupicard_barclay::argparser::command_line_argument_parser::{
    ArgumentSpec as Spec, CommandLineArgumentParser, ParsedArguments,
};

#[derive(Clone, Copy, PartialEq, Eq)]
pub(crate) enum Mode { Iterative, LocalAssembly, Reinterpret, Walker }

impl Mode {
    pub(crate) fn name(self) -> &'static str {
        match self {
            Self::Walker => "StructuralVariantDiscoverer",
            Self::Iterative => "DiscoverVariantsFromContigAlignmentsSAMSpark",
            Self::LocalAssembly => "SvDiscoverFromLocalAssemblyContigAlignmentsSpark",
            Self::Reinterpret => "CpxVariantReInterpreterSpark",
        }
    }

    pub(crate) fn options(self) -> Vec<(&'static str, Option<&'static str>)> {
        let mut options = DISCOVERY.to_vec();
        if self != Self::Iterative {
            options.push(("non-canonical-contig-names-file", None));
        }
        if self == Self::Reinterpret {
            options.extend([("cpx-vcf", None), ("prefix-out-vcf", None)]);
        } else if self == Self::Walker {
            options.push(("outputVCFName", None));
        } else {
            options.push(("output", None));
        }
        if self == Self::LocalAssembly {
            options.push(("write-sam", Some("false")));
        }
        options
    }
}

const DISCOVERY: [(&str, Option<&str>); 9] = [
    ("min-align-length", Some("50")),
    ("min-mq", Some("30")),
    ("truth-vcf", None),
    ("assembly-imprecise-evidence-overlap-uncertainty", Some("100")),
    ("imprecise-variant-evidence-threshold", Some("7")),
    ("cnv-calls", None),
    ("truth-interval-padding", Some("50")),
    ("max-callable-imprecise-deletion-size", Some("15000")),
    ("debug-mode", Some("false")),
];

pub(crate) fn specs(mode: Mode) -> Vec<Spec<'static>> {
    let mut fields = read_walker_native::ARGS.iter().copied()
        .filter(|spec| mode == Mode::Walker || !matches!(spec.name, "disable-bam-index-caching" | "add-output-sam-program-record"))
        .filter(|spec| !matches!(mode, Mode::Reinterpret | Mode::Walker) || spec.name != "output")
        .collect::<Vec<_>>();
    for field in &mut fields {
        if matches!(field.name, "reference" | "input" | "output") {
            field.required = true;
        }
    }
    for (name, _) in mode.options() {
        let short = match name {
            "min-mq" => "mq",
            "non-canonical-contig-names-file" => "alt-tigs",
            "outputVCFName" => "O",
            "output" => continue,
            _ => "",
        };
        let mut spec = Spec::new(name, short, matches!(name, "write-sam" | "debug-mode"), false);
        spec.required = matches!(name, "cpx-vcf" | "prefix-out-vcf" | "outputVCFName");
        fields.push(spec);
    }
    if mode != Mode::Walker {
        fields.extend_from_slice(crate::spark_command_line_argument_collection::ARGUMENTS);
        fields.extend(crate::reads_spark_sink::ARGUMENTS);
        fields.extend([
            Spec::new(crate::spark_command_line_program::SPARK_PROGRAM_NAME_LONG_NAME, "", false, false),
            Spec::new("bam-partition-size", "", false, false),
            Spec::new("use-nio", "", true, false),
        ]);
    }
    fields.extend(read_walker_native::library::ARGUMENTS.iter().map(|(spec, _)| *spec));
    fields.extend([
        Spec::new("use-jdk-inflater", "jdk-inflater", true, false),
        Spec::new("use-jdk-deflater", "jdk-deflater", true, false),
        Spec::new("create-output-variant-index", "OVI", true, false),
    ]);
    fields
}

fn usage(mode: Mode, fields: &[Spec<'_>]) -> String {
    let tool = mode.name();
    let tail = if mode == Mode::Reinterpret {
        "--cpx-vcf <vcf> --prefix-out-vcf <prefix>"
    } else if mode == Mode::Walker { "-O <vcf>" } else { "-O <prefix>" };
    let description = if mode == Mode::Walker {
        "Call structural variants from queryname-sorted assembly contig alignments."
    } else {
        "Call structural variants from assembled contig alignments on the local Spark backend."
    };
    let mut text = format!(
        "USAGE: {tool} -I <alignments> -R <reference> {tail}\n\
         {description}\n\
         Version:4.7.0.0\n"
    );
    for required in [true, false] {
        text.push_str(if required { "\nRequired Arguments:\n" } else { "\nOptional Arguments:\n" });
        for field in fields.iter().filter(|f| f.required == required) {
            text.push_str("--");
            text.push_str(field.name);
            if !field.short.is_empty() && field.short != field.name {
                text.push_str(",-");
                text.push_str(field.short);
            }
            text.push_str(if field.flag { " <Boolean>" } else { " <value>" });
            if field.collection { text.push_str(" (repeatable)"); }
            text.push('\n');
        }
    }
    text.push_str("--help,-h\n--version\n--arguments_file <path>\n--showHidden <Boolean>\n");
    text
}

pub(crate) struct DiscoverySettings {
    pub thresholds: Args,
    pub padding: i32,
    pub uncertainty: i32,
    pub evidence: i32,
    pub length: i32,
}

pub(crate) fn validateParams(mode: Mode, args: &ParsedArguments<'_>) -> HtsResult<(Args, i32)> {
    let settings = discoverySettings(mode, args)?;
    Ok((settings.thresholds, settings.padding))
}

pub(crate) fn discoverySettings(mode: Mode, args: &ParsedArguments<'_>) -> HtsResult<DiscoverySettings> {
    let integer = |key: &str, default: i32| {
        args.get(key).map_or(Ok(default), |raw| crate::apply_bqsr_unique_arguments::integer(key, raw))
    };
    let thresholds = Args {
        minAlignLength: integer("min-align-length", Args::DEFAULT_MIN_ALIGNMENT_LENGTH)?,
        minMQ: integer("min-mq", Args::ASSEMBLY_ALIGNMENT_MQ_FILTER_DEFAULT)?,
    };
    let uncertainty = integer("assembly-imprecise-evidence-overlap-uncertainty",
                              Args::DEFAULT_ASSEMBLED_IMPRECISE_EVIDENCE_OVERLAP_UNCERTAINTY)?;
    let evidence = integer("imprecise-variant-evidence-threshold", Args::DEFAULT_IMPRECISE_VARIANT_EVIDENCE_THRESHOLD)?;
    let padding = integer("truth-interval-padding", 50)?;
    let length = integer("max-callable-imprecise-deletion-size", Args::DEFAULT_MAX_CALLABLE_IMPRECISE_DELETION_SIZE)?;
    for (name, value) in [
        ("minAlignLength", thresholds.minAlignLength),
        ("assemblyImpreciseEvidenceOverlapUncertainty", uncertainty),
        ("impreciseVariantEvidenceThreshold", evidence),
        ("truthIntervalPadding", padding),
        ("maxCallableImpreciseVariantDeletionSize", length),
    ] {
        // The standalone CPX tool and ReadWalker bind these fields without calling validate().
        if matches!(mode, Mode::Iterative | Mode::LocalAssembly) && value <= 0 {
            return Err(Failure(3, format!("java.lang.IllegalArgumentException: invalid value provided to {name}: {value}")));
        }
    }
    Ok(DiscoverySettings { thresholds, padding, uncertainty, evidence, length })
}

fn runTool(mode: Mode, ctx: GATKSparkTool<'_>, args: &ParsedArguments<'_>) -> HtsResult<()> {
    let (thresholds, padding) = validateParams(mode, args)?;
    let reads = ctx.reads.ok_or("Missing input")?;
    let header = reads.sharedHeader();
    let cnv = if mode == Mode::Reinterpret { None }
              else { broadcastCNVCalls(&header, args.get("cnv-calls"))? };
    let output = match mode {
        Mode::Walker => unreachable!("ReadWalker uses its own traversal"),
        Mode::Iterative => getVcfOutputPath(args.get("output").ok_or("Missing output")?, &header)?,
        Mode::LocalAssembly => getOutputPrefix(args.get("output").ok_or("Missing output")?, &header)?,
        Mode::Reinterpret => args.get("prefix-out-vcf").ok_or("Missing prefix-out-vcf")?.to_owned(),
    };
    let spec = HtsPath::new(args.get("reference").ok_or("Missing reference")?).map_err(user)?;
    let reference = ReferenceMultiSparkSource::new(&spec, IDENTITY_FUNCTION)?;
    let mut lines = Vec::new();
    crate::variant_walker_base_native::getDefaultToolVCFHeaderLines(&mut lines, args, mode.name(), &mode.options())?;
    let logger = |line: &str| {
        if !matches!(args.get("verbosity"), Some("ERROR" | "WARNING" | "OFF")) {
            eprintln!("{line}");
        }
    };
    let metadata = SvDiscoveryInputMetaData::new(
        &thresholds, args.get("non-canonical-contig-names-file"), output, None, None, None, cnv.as_ref(), &header,
        &reference, &lines, Some(&logger),
    )?;
    // Supplementary records can be arbitrarily far from the primary. A
    // partition boundary or coordinate sort must never split a read name.
    let mut records = Vec::new();
    reads.forEachOwnedRead(ctx.filters, ctx.intervals.as_deref(), ctx.unmapped, |read| {
        if mode != Mode::Iterative || !read.isSecondaryAlignment() {
            records.push(read);
        }
        Ok(())
    })?;
    let truth = args.get("truth-vcf").map(|vcf| TruthEvaluation { vcf, padding });
    match mode {
        Mode::Walker => unreachable!("ReadWalker uses its own traversal"),
        Mode::Iterative => {
            let contigs = SAMFormattedContigAlignmentParser::new(&records, true).getAlignedContigs()?;
            drop(records);
            let variants = discoverVariantsFromChimeras(&metadata, &contigs, truth)?;
            writeAnnotatedVariants(&metadata, variants)
        }
        Mode::LocalAssembly => crate::sv_discover_from_local_assembly::runTool(
            &metadata, &records, truth, args.get("debug-mode") == Some("true"),
            args.get("write-sam") == Some("true"),
        ),
        Mode::Reinterpret => crate::cpx_variant_reinterpreter::runTool(
            &metadata, &records, args.get("cpx-vcf").ok_or("Missing cpx-vcf")?,
            ctx.intervals.as_deref(), truth,
        ),
    }
}

pub(crate) fn instanceMain(mode: Mode, raw: &[String]) -> HtsResult<()> {
    let fields = specs(mode);
    let args = CommandLineArgumentParser::new(&fields).parseArgumentsWithPlugins(raw, |_| Ok(()))
        .map_err(|e| Failure(1, e.message))?;
    if args.get("help") == Some("true") {
        eprint!("{}", usage(mode, &fields));
        return Ok(());
    }
    if args.get("version") == Some("true") {
        eprintln!("Version:4.7.0.0");
        return Ok(());
    }
    crate::command_line_program_native::checkTempDir(crate::queryname_sam::scalarGATKPath(&args, "tmp-dir"))?;
    if mode == Mode::Walker {
        return crate::structural_variant_discoverer::traverse(&args);
    }
    crate::reads_spark_sink::validateArguments(&args)?;
    SparkCommandLineProgram::new(mode.name(), &args).doWork(&args, |context| {
        let ctx = GATKSparkTool::initializeInputs(context, &args, &["MappedReadFilter"])?;
        runTool(mode, ctx, &args)
    })
}

pub(crate) fn run_cli_os(argv: &[std::ffi::OsString]) -> std::process::ExitCode {
    runMode(Mode::Iterative, argv)
}

pub(crate) fn runMode(mode: Mode, argv: &[std::ffi::OsString]) -> std::process::ExitCode {
    let raw = argv.iter().map(|s| s.to_str().map(str::to_owned)
        .ok_or_else(|| Failure(1, "Invalid UTF-8 argument".into()))).collect::<HtsResult<Vec<_>>>();
    report(raw.and_then(|values| instanceMain(mode, &values)))
}

#[cfg(test)]
mod tests {
    use super::*;

    fn raw(args: &[&str]) -> Vec<String> {
        args.iter().map(|s| s.to_string()).collect()
    }

    #[test]
    fn help_and_invalid_operands_do_not_open_inputs() {
        let fields = specs(Mode::Iterative);
        let text = usage(Mode::Iterative, &fields);
        for arg in ["--input,-I", "--output,-O", "--reference,-R", "--min-mq,-mq",
                    "--truth-vcf", "--truth-interval-padding", "--cnv-calls"] {
            assert!(text.contains(arg), "missing {arg}");
        }
        assert!(instanceMain(Mode::Iterative, &raw(&["--help"])).is_ok());
        for missing in ["-I", "-R", "-O"] {
            let mut args = Vec::new();
            for flag in ["-I", "-R", "-O"] {
                if flag != missing { args.extend([flag, "unopened"]); }
            }
            assert_eq!(instanceMain(Mode::Iterative, &raw(&args)).unwrap_err().0, 1);
        }
    }

    #[test]
    fn validation_checks_five_positive_fields_but_does_not_restrict_min_mq() {
        let fields = specs(Mode::Iterative);
        let parser = CommandLineArgumentParser::new(&fields);
        for key in [
            "--min-align-length", "--assembly-imprecise-evidence-overlap-uncertainty",
            "--imprecise-variant-evidence-threshold", "--truth-interval-padding",
            "--max-callable-imprecise-deletion-size", "-mq",
        ] {
            let args = raw(&["-I", "unused.sam", "-R", "unused.fasta", "-O", "unused", key, "0"]);
            let bound = parser.parseArgumentsWithPlugins(&args, |_| Ok(())).unwrap();
            let result = validateParams(Mode::Iterative, &bound);
            if key == "-mq" {
                assert_eq!(result.unwrap().0.minMQ, 0);
            } else {
                assert!(matches!(result, Err(failure) if failure.0 == 3));
            }
        }
    }

    #[test]
    fn discovery_and_reinterpretation_require_distinct_output_options() {
        let local = usage(Mode::LocalAssembly, &specs(Mode::LocalAssembly));
        assert!(local.contains("--write-sam") && local.contains("--output,-O"));
        assert!(!local.contains("--cpx-vcf"));
        let fields = specs(Mode::Reinterpret);
        let text = usage(Mode::Reinterpret, &fields);
        for option in ["--prefix-out-vcf", "--cpx-vcf", "--non-canonical-contig-names-file,-alt-tigs"] {
            assert!(text.contains(option));
        }
        assert!(!text.contains("--output,-O") && !text.contains("--write-sam"));
        for missing in ["--prefix-out-vcf", "--cpx-vcf"] {
            let args = raw(&["-I", "unused.sam", "-R", "unused.fasta", missing, "unused"]);
            assert!(matches!(instanceMain(Mode::Reinterpret, &args), Err(err) if err.0 == 1));
        }
    }

    #[test]
    fn local_discovery_and_cpx_reinterpretation_filter_assembly_reads_by_name() {
        use std::fs;
        use std::time::{SystemTime, UNIX_EPOCH};
        let dir = std::env::temp_dir().join(format!("rugatk-local-cpx-{}-{}",
            std::process::id(), SystemTime::now().duration_since(UNIX_EPOCH).unwrap().as_nanos()));
        fs::create_dir(&dir).unwrap();
        let fasta = dir.join("ref.fasta");
        let sam = dir.join("input.sam");
        let sq = "@SQ\tSN:20\tLN:1000\n";
        fs::write(&fasta, format!(">20\n{}\n", "A".repeat(1000))).unwrap();
        fs::write(dir.join("ref.fasta.fai"), "20\t1000\t4\t1000\t1001\n").unwrap();
        fs::write(dir.join("ref.dict"), format!("@HD\tVN:1.6\n{sq}")).unwrap();
        let mut input = format!("@HD\tVN:1.6\tSO:coordinate\n{sq}@RG\tID:rg\tSM:sample\n");
        for (flags, start, cigar) in [(0, 101, "50M50S"), (2048, 301, "50S50M")] {
            input.push_str(&format!("tig\t{flags}\t20\t{start}\t60\t{cigar}\t*\t0\t0\t{}\t*\tRG:Z:rg\tNM:i:0\tAS:i:50\n", "A".repeat(100)));
        }
        fs::write(&sam, &input).unwrap();
        let common = raw(&["-R", fasta.to_str().unwrap(), "-I", sam.to_str().unwrap(),
                           "--add-output-vcf-command-line", "false"]);
        let mut local = common.clone();
        local.extend(raw(&["-O", dir.to_str().unwrap(), "--write-sam", "true"]));
        instanceMain(Mode::LocalAssembly, &local).unwrap();
        for (suffix, n) in [
            ("NonComplex.vcf", 1), ("Complex.vcf", 0), ("merged_simple.vcf", 1),
            ("cpx_reinterpreted_simple_1_seg.vcf", 0), ("cpx_reinterpreted_simple_multi_seg.vcf", 0),
        ] {
            let text = fs::read_to_string(dir.join(format!("sample_{suffix}"))).unwrap();
            assert!(text.contains("#CHROM\tPOS\tID"));
            let calls: Vec<_> = text.lines().filter(|r| !r.starts_with('#')).collect();
            assert_eq!(calls.len(), n, "{suffix}");
            if n == 1 { assert!(calls[0].starts_with("20\t150\tDEL_20_150_300\tA\t<DEL>\t")); }
        }
        for label in ["AMBIGUOUS", "INCOMPLETE", "UNINFORMATIVE"] {
            let bam = fs::read(dir.join(format!("sample_{label}.bam"))).unwrap();
            assert!(bam.starts_with(&[0x1f, 0x8b]) && bam.len() > 28);
        }
        // A valid SAM record that cannot form an assembly on its own.
        input.push_str(&format!("orphan\t2048\t20\t501\t60\t100M\t*\t0\t0\t{}\t*\tRG:Z:rg\tNM:i:0\tAS:i:100\n", "A".repeat(100)));
        fs::write(&sam, &input).unwrap();
        let vcf = dir.join("cpx.vcf");
        let mut header = String::from("##fileformat=VCFv4.2\n##contig=<ID=20,length=1000>\n");
        for (key, number, kind) in [
            ("END","1","Integer"), ("SVTYPE","1","String"), ("SEGMENTS",".","String"),
            ("ALT_ARRANGEMENT",".","String"), ("SEQ_ALT_HAPLOTYPE","1","String"),
            ("CTG_NAMES",".","String"), ("MAPPING_QUALITIES",".","Integer"), ("MAX_ALIGN_LENGTH","1","Integer"),
        ] {
            header.push_str(&format!("##INFO=<ID={key},Number={number},Type={kind},Description=\"{key}\">\n"));
        }
        header.push_str("#CHROM\tPOS\tID\tREF\tALT\tQUAL\tFILTER\tINFO\n");
        let records = format!("{header}20\t101\tone\tA\t<CPX>\t.\tPASS\tEND=200;SVTYPE=CPX;SEGMENTS=20:101-200;ALT_ARRANGEMENT=-1;CTG_NAMES=orphan;MAPPING_QUALITIES=60;MAX_ALIGN_LENGTH=100;SEQ_ALT_HAPLOTYPE={}\n\
            20\t301\tmany\tA\t<CPX>\t.\tPASS\tEND=400;SVTYPE=CPX;SEGMENTS=20:301-350,20:350-400;ALT_ARRANGEMENT=-1,UINS-49;CTG_NAMES=tig;MAPPING_QUALITIES=60;MAX_ALIGN_LENGTH=50;SEQ_ALT_HAPLOTYPE={}\n",
            "T".repeat(100), "T".repeat(99));
        fs::write(&vcf, &records).unwrap();
        let run = |prefix: &str| {
            let mut args = common.clone();
            args.extend(raw(&["--cpx-vcf", vcf.to_str().unwrap(),
                              "--prefix-out-vcf", dir.join(prefix).to_str().unwrap()]));
            instanceMain(Mode::Reinterpret, &args)
        };
        run("derived").unwrap();
        for (suffix, ids) in [
            ("1_seg", vec!["INV_20_100_200_CPX_DERIVED"]),
            ("multi_seg", vec!["INV_20_300_350_CPX_DERIVED", "DEL_20_350_399_CPX_DERIVED",
                               "INS_20_400_400_CPX_DERIVED"]),
        ] {
            let text = fs::read_to_string(dir.join(format!("derived_{suffix}.vcf"))).unwrap();
            let actual: Vec<_> = text.lines().filter(|r| !r.starts_with('#'))
                .map(|r| r.split('\t').nth(2).unwrap()).collect();
            assert_eq!(actual, ids);
        }
        fs::write(&vcf, records.replace("CTG_NAMES=tig;", "CTG_NAMES=orphan;")).unwrap();
        assert!(matches!(run("invalid"), Err(err) if err.1.contains("no primary alignment for read orphan")));
        for suffix in ["1_seg", "multi_seg"] {
            assert!(!dir.join(format!("invalid_{suffix}.vcf")).exists());
        }
        assert_eq!(fs::read_to_string(&sam).unwrap(), input);
        fs::remove_dir_all(&dir).unwrap();
    }

    #[test]
    fn reads_interleaved_sam_and_writes_one_grouped_deletion_to_an_existing_directory() {
        use std::fs;
        use std::time::{SystemTime, UNIX_EPOCH};
        let dir = std::env::temp_dir().join(format!("rugatk-discover-{}-{}",
            std::process::id(), SystemTime::now().duration_since(UNIX_EPOCH).unwrap().as_nanos()));
        fs::create_dir(&dir).unwrap();
        let fasta = dir.join("ref.fasta");
        let sam = dir.join("input.sam");
        let sq = "@SQ\tSN:20\tLN:1000\n";
        fs::write(&fasta, format!(">20\n{}\n", "A".repeat(1000))).unwrap();
        fs::write(dir.join("ref.fasta.fai"), "20\t1000\t4\t1000\t1001\n").unwrap();
        fs::write(dir.join("ref.dict"), format!("@HD\tVN:1.6\n{sq}")).unwrap();
        let mut input = format!("@HD\tVN:1.6\tSO:coordinate\n{sq}@RG\tID:rg\tSM:sample\n");
        for (flags, start, cigar) in [(0, 101, "50M50S"), (2048, 301, "50S50M")] {
            for name in ["z", "a"] {
                input.push_str(&format!("{name}\t{flags}\t20\t{start}\t60\t{cigar}\t*\t0\t0\t{}\t*\tRG:Z:rg\tNM:i:0\tAS:i:50\n", "A".repeat(100)));
            }
        }
        fs::write(&sam, &input).unwrap();
        let output = dir.join("sample_inv_del_ins.vcf");
        let args = raw(&[
            "-R", fasta.to_str().unwrap(), "-I", sam.to_str().unwrap(), "-O", dir.to_str().unwrap(),
            "--add-output-vcf-command-line", "false", "--min-align-length", "51", "-mq", "61",
        ]);
        instanceMain(Mode::Iterative, &args).unwrap();
        let vcf = fs::read_to_string(&output).unwrap();
        let calls: Vec<_> = vcf.lines().filter(|s| !s.starts_with('#')).collect();
        assert_eq!(calls.len(), 1);
        assert!(calls[0].starts_with("20\t150\tDEL_20_150_300\tA\t<DEL>\t"));
        for attr in ["END=300", "SVTYPE=DEL", "SVLEN=-150", "CTG_NAMES=a,z", "TOTAL_MAPPINGS=2"] {
            assert!(calls[0].split('\t').nth(7).unwrap().split(';').any(|v| v == attr), "{attr}");
        }
        assert_eq!(fs::read_to_string(&sam).unwrap(), input);
        let mut rejected = args.clone();
        rejected[5] = output.to_str().unwrap().to_owned();
        assert!(instanceMain(Mode::Iterative, &rejected).is_err());
        assert_eq!(fs::read_to_string(&output).unwrap(), vcf);
        fs::remove_dir_all(&dir).unwrap();
    }
}
