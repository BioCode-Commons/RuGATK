//! Container-preserving SplitCRAM for local inputs and decimal shard templates.
#![allow(non_snake_case)]
use crate::{
    failure::{Failure, HtsResult},
    gatk_path::GATKPath,
    queryname_sam::exception,
};
use ruhtsjdk::htsjdk::samtools::{
    cram::{
        build::{CramContainerIterator, CramIO},
        io::InputStreamUtils,
        structure::{block::Block, Container},
    },
    util::FormatUtil,
};
use rupicard_barclay::argparser::command_line_argument_parser::{
    ArgumentSpec as Spec, ParsedArguments,
};
use std::{
    ffi::OsStr,
    io::{self, BufReader, BufWriter, Write},
    process::ExitCode,
};

pub const DEFAULT_SHARD_RECORDS: i64 = 10_000_000;
const RUNTIME: &str = "java.lang.RuntimeException";
const OPTIONS: &[Spec<'static>] = &[
    Spec::new("input", "I", false, false).required().taggable(),
    Spec::new("output", "O", false, false),
    Spec::new("shard-records", "", false, false),
    Spec::new("shard-max-output-count", "", false, false),
];

fn onStartup(template: &str) -> HtsResult<()> {
    // Explicitly clearing the string reaches Pattern.matcher(null), before
    // any attempt to open the input. Omission keeps the default template.
    if template == "null" {
        return Err(exception(
            "java.lang.NullPointerException",
            r#"Cannot invoke "java.lang.CharSequence.length()" because "this.text" is null"#,
        ));
    }
    // numeratorFormat.matcher(...).find(), independently of the later String.format.
    if !template.match_indices('%').any(|(i, _)| {
        template[i + 1..]
            .trim_start_matches(|c: char| c.is_ascii_digit())
            .starts_with('d')
    }) {
        return Err(exception(
            "java.lang.IllegalArgumentException",
            format!("output template missing a %d enumerator formatter: {template}"),
        ));
    }
    Ok(())
}

fn nextOutputStream(mut template: &str, shard: i32) -> HtsResult<BufWriter<Box<dyn Write + Send>>> {
    let mut filename = String::new();
    let mut used = false;
    while let Some((prefix, rest)) = template.split_once('%') {
        filename.push_str(prefix);
        if let Some(tail) = rest.strip_prefix('%') {
            filename.push('%');
            template = tail;
            continue;
        }
        if let Some(tail) = rest.strip_prefix('n') {
            filename.push('\n');
            template = tail;
            continue;
        }
        let tail = rest.trim_start_matches(|c: char| c.is_ascii_digit());
        let digits = &rest[..rest.len() - tail.len()];
        template = tail.strip_prefix('d').ok_or_else(|| {
            Failure(
                69,
                "SplitCRAM requires a decimal shard index (%d) in its local output template".into(),
            )
        })?;
        if digits.starts_with("00") {
            return Err(exception(
                "java.util.DuplicateFormatFlagsException",
                "Flags = '0'",
            ));
        }
        if digits == "0" {
            return Err(exception("java.util.MissingFormatWidthException", "%0d"));
        }
        let width = if digits.is_empty() {
            0
        } else {
            FormatUtil::new()
                .parseInt(digits)
                .map_err(|_| exception("java.util.IllegalFormatWidthException", i32::MIN))?
                as usize
        };
        if used {
            return Err(exception(
                "java.util.MissingFormatArgumentException",
                format!("Format specifier '%{digits}d'"),
            ));
        }
        used = true;
        if width > 4096 {
            return Err(Failure(
                69,
                "SplitCRAM output field exceeds the local path limit".into(),
            ));
        }
        if digits.starts_with('0') {
            filename.push_str(&format!("{shard:0width$}"));
        } else {
            filename.push_str(&format!("{shard:width$}"));
        }
    }
    filename.push_str(template);
    Ok(BufWriter::new(GATKPath::new(&filename)?.getOutputStream()?))
}

fn io_failure(e: io::Error) -> Failure {
    exception("htsjdk.samtools.util.RuntimeIOException", e)
}

fn bind(args: &ParsedArguments<'_>) -> HtsResult<(i64, i32)> {
    let bad_value = |name: &str, value: &str, ty: &str| {
        Failure(1, format!("Argument {name} has a bad value: {value}. Failure constructing '{ty}' from the string '{value}'."))
    };
    let format = FormatUtil::new();
    let shardRecords = match args.get("shard-records") {
        Some("null") => return Err(Failure(1,
            "Illegal argument value: Argument 'shard-records' is not a nullable argument type.".into())),
        Some(s) => format
            .parseLong(s)
            .map_err(|_| bad_value("shard-records", s, "Long"))?,
        None => DEFAULT_SHARD_RECORDS,
    };
    let shardMaxOutputCount = match args.get("shard-max-output-count") {
        Some("null") => return Err(Failure(1,
            "Illegal argument value: Argument 'shard-max-output-count' is not a nullable argument type.".into())),
        Some(s) => format
            .parseInt(s)
            .map_err(|_| bad_value("shard-max-output-count", s, "Integer"))?,
        None => 0,
    };
    Ok((shardRecords, shardMaxOutputCount))
}

fn doWork(args: &ParsedArguments<'_>, (shardRecords, shardMaxOutputCount): (i64, i32)) -> HtsResult<()> {
    let input = GATKPath::fromArguments(args, "input")?;
    let template = args.get("output").unwrap_or("output_%04d.cram");
    onStartup(template)?;
    let file = input.ok_or_else(|| {
        exception(
            "java.lang.NullPointerException",
            r#"Cannot invoke "org.broadinstitute.hellbender.engine.GATKPath.getInputStream()" because "this.cramInput" is null"#,
        )
    })?.getInputStream()?;
    let mut it = CramContainerIterator::new(InputStreamUtils::fromReader(BufReader::new(file)))
        .map_err(|e| exception(RUNTIME, e))?;
    let version = it.getCramHeader().unwrap().getCRAMVersion();
    let mut shard = 0_i32;
    while it.hasNext().map_err(io_failure)? {
        // In GATK 4.7.0.0 shardOuputCount is reset *inside* the outer loop.
        // Thus only a nonzero maximum <= 1 can terminate it before EOF.
        let stopAfterShard = shardMaxOutputCount != 0 && shardMaxOutputCount <= 1;
        if shardRecords <= 0 && !stopAfterShard {
            return Err(Failure(
                69,
                "SplitCRAM would produce unbounded empty shards for these arguments".into(),
            ));
        }
        let mut os = nextOutputStream(template, shard)?;
        shard = shard.wrapping_add(1);
        CramIO::writeCramHeader(it.getCramHeader().unwrap(), &mut os).map_err(io_failure)?;
        Block::with_file_header_compression_level(
            crate::gkl_bgzf::SAMJDK_COMPRESSION_LEVEL,
            || Container::writeSAMFileHeaderContainer(&version, it.getSamFileHeader(), &mut os),
        )
        .map_err(io_failure)?
        .map_err(io_failure)?;
        let mut records = 0_i64;
        // hasNext performs one-container lookahead even when the shard is full.
        while it.hasNext().map_err(io_failure)? && records < shardRecords {
            let mut container = it.nextContainer().unwrap();
            container.write(&version, &mut os).map_err(io_failure)?;
            records = records.wrapping_add(i64::from(
                container.getContainerHeader().getNumberOfRecords(),
            ));
        }
        CramIO::writeCramEOF(&version, &mut os).map_err(io_failure)?;
        os.flush()
            .map_err(|e| exception("org.broadinstitute.hellbender.exceptions.GATKException", e))?;
        if stopAfterShard {
            break;
        }
    }
    it.close().map_err(io_failure)
}

pub fn run_os(args: &[impl AsRef<OsStr>]) -> ExitCode {
    crate::command_line_program_native::runFileCommandWithSetup(
        args,
        OPTIONS,
        crate::main_program::ToolUsage::SplitCRAM,
        Some(("SplitCRAM", crate::tool_status::ToolStatus::Experimental)),
        bind,
        doWork,
    )
}
