//! Select complete templates from an unfiltered local Spark read traversal.
#![allow(non_snake_case)]
use crate::{
    failure::{Failure, HtsResult},
    gatk_spark_tool::GATKSparkTool,
    read_walker_native::Filter,
    reads_spark_sink::{ReadsSparkSink, WriteArguments},
    variant_walker::native::user,
};
use ruhtsjdk::htsjdk::{
    io::{HtsPath, IOPath},
    samtools::util::IOUtil,
};
use rupicard_barclay::argparser::command_line_argument_parser::{
    ArgumentSpec as Spec, ParsedArguments,
};
use std::{collections::HashSet, fs::File, io::Read, path::Path};

pub(crate) const ARGUMENTS: [Spec<'static>; 2] = [
    Spec::new("read-name-file", "f", false, false).required(),
    Spec::new("invert-match", "v", true, false),
];

pub(crate) fn readNameFile(raw: &str) -> HtsResult<Vec<u8>> {
    if raw.starts_with("gs://") || raw.starts_with("hdfs://") {
        return Err(Failure(69, "A local read-name file is required.".into()));
    }
    let path = Path::new(raw);
    let failure = |cause: &str| {
        user(format!(
            "Couldn't read file. Error was: {raw} with exception: {raw} ({cause})"
        ))
    };
    if path.is_dir() {
        return Err(failure("Is a directory"));
    }
    let mut reader: Box<dyn Read> = if IOUtil::hasBlockCompressedExtension(raw) {
        if !path.exists() {
            return Err(failure("No such file or directory"));
        }
        IOUtil::openGzipFileForReading(path).map_err(user)?
    } else {
        Box::new(File::open(path).map_err(|e| {
            let message = e.to_string();
            failure(message.split(" (os error ").next().unwrap_or(&message))
        })?)
    };
    let mut bytes = Vec::new();
    reader.read_to_end(&mut bytes).map_err(|_|Failure(3,format!("org.broadinstitute.hellbender.exceptions.GATKException: Unable to read names file from {raw}")))?;
    Ok(bytes)
}

fn parseReadNames(mut input: &str) -> HashSet<&str> {
    let mut names = HashSet::new();
    while !input.is_empty() {
        // BufferedReader.readLine accepts CR, LF and CRLF without trimming
        // whitespace. Only one initial @ and the two ordered suffixes are
        // removed. A duplicated name is retained exactly once.
        let (line, rest) = if let Some(i) = input.find(['\r', '\n']) {
            let rest = &input[i + 1..];
            let rest = if input.as_bytes()[i] == b'\r' {
                rest.strip_prefix('\n').unwrap_or(rest)
            } else {
                rest
            };
            (&input[..i], rest)
        } else {
            (input, "")
        };
        let name = line.strip_prefix('@').unwrap_or(line);
        let name = name.strip_suffix("/1").unwrap_or(name);
        names.insert(name.strip_suffix("/2").unwrap_or(name));
        input = rest;
    }
    names
}

fn getGatkReadBooleanFunction(names: HashSet<&str>, invertFilter: bool) -> (Filter<'_>, bool) {
    (Filter::ReadName(names), invertFilter)
}

pub(crate) fn runTool(
    ctx: GATKSparkTool,
    args: &ParsedArguments,
    settings: WriteArguments,
) -> HtsResult<()> {
    let raw = args
        .get("read-name-file")
        .ok_or("Missing read names file")?;
    let bytes = readNameFile(raw)?;
    let input = String::from_utf8_lossy(&bytes);
    let predicate = getGatkReadBooleanFunction(
        parseReadNames(&input),
        args.get("invert-match") == Some("true"),
    );
    let reads = ctx.reads.ok_or("Missing reads")?;
    if ctx.intervals.is_some() && !reads.hasIndex() {
        let path = HtsPath::new(args.get("input").ok_or("Missing reads")?).map_err(user)?;
        let uri = path.getURI().replacen("file:///", "file:/", 1);
        return Err(Failure(3,format!("java.lang.IllegalArgumentException: Intervals set but no index file found for {uri}")));
    }
    let header = reads.sharedHeader();
    // getUnfilteredReads() validates plugin arguments but bypasses their
    // predicates. Preserve traversal order and filter just by template name.
    let selected = GATKSparkTool {
        reads: Some(reads),
        intervals: ctx.intervals,
        unmapped: ctx.unmapped,
        workers: ctx.workers,
        javaSerializer: ctx.javaSerializer,
        filters: vec![predicate],
    };
    ReadsSparkSink::writeReads(selected, args, header, false, settings)
}
