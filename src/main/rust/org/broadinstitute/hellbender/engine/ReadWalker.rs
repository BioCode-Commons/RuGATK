//! Traverse local alignments decoded by HTSJDK.

use std::fs;

#[path = "../cmdline/GATKPlugin/GATKReadFilterPluginDescriptor.rs"]
mod filter_options;
#[path = "filters/FragmentLengthReadFilter.rs"]
mod fragment_length_filter;
#[path = "filters/MappingQualityReadFilter.rs"]
mod mapping_quality_filter;
#[path = "filters/ReadLengthReadFilter.rs"]
mod read_length_filter;
#[path = "ReadsPathDataSource.rs"]
pub(crate) mod source;
use crate::{
    reference_types::{Failure, HtsResult},
    sam_record_read::ReadData,
};
use source::{Dictionary, Header};

#[derive(Default)]
struct Options<'a> {
    inputs: Vec<&'a str>,
    output: Option<&'a str>,
    reference: Option<&'a str>,
    disable_all: bool,
    disable_wellformed: bool,
    filters: Vec<filter_options::Filter>,
}

fn parse_options(args: &[String], user_filters: bool) -> Result<Options<'_>, String> {
    let mut options = Options::default();
    let mut filter_args = filter_options::FilterArguments::default();
    let mut args = args.iter().map(String::as_str).peekable();
    while let Some(flag) = args.next() {
        if flag == "--disable-tool-default-read-filters" {
            options.disable_all = match args.peek().copied() {
                Some("true") | Some("false") => args.next() == Some("true"),
                _ => true,
            };
            continue;
        }
        if user_filters {
            if matches!(flag, "-RF" | "--read-filter") {
                let name = args
                    .next()
                    .ok_or_else(|| format!("Missing filter name for {flag}"))?;
                filter_args.enable(name)?;
                continue;
            }
            if let Some(field) = filter_args.number(flag) {
                let value = args
                    .next()
                    .ok_or_else(|| format!("Missing integer for {flag}"))?;
                let integer = value
                    .parse::<i32>()
                    .map_err(|_| format!("Invalid integer for {flag}: {value}"))?;
                if field.replace(integer).is_some() {
                    return Err(format!("{flag} was specified more than once"));
                }
                continue;
            }
        }
        if !matches!(
            flag,
            "-I" | "--input"
                | "-O"
                | "--output"
                | "-R"
                | "--reference"
                | "-DF"
                | "--disable-read-filter"
        ) {
            return Err(format!("Unsupported read traversal argument: {flag}"));
        }
        let value = args
            .next()
            .filter(|v| !v.starts_with('-'))
            .ok_or_else(|| format!("Missing value for {flag}"))?;
        let field = match flag {
            "-I" | "--input" => {
                options.inputs.push(value);
                continue;
            }
            "-O" | "--output" => &mut options.output,
            "-R" | "--reference" => &mut options.reference,
            _ => {
                if value != "WellformedReadFilter" {
                    return Err(format!("Unsupported read filter: {value}"));
                }
                options.disable_wellformed = true;
                continue;
            }
        };
        if field.replace(value).is_some() {
            return Err(format!("This traversal supports a single {flag} value"));
        }
    }
    if options.inputs.is_empty() {
        return Err("Missing required argument --input (-I)".into());
    }
    options.filters = filter_args.resolve(options.disable_all, options.disable_wellformed)?;
    Ok(options)
}

fn validate_dictionary(reference: &Dictionary, reads: &Header, cram: bool) -> HtsResult<()> {
    let index: std::collections::HashMap<_, _> =
        reference.iter().map(|(n, len)| (n, len)).collect();
    let mut common = 0;
    let mut missing = Vec::new();
    let mut unequal = None;
    for (name, len) in &reads.seqs {
        if let Some(&other) = index.get(name) {
            common += 1;
            if *len != 0 && *other != 0 && len != other && unequal.is_none() {
                unequal = Some((name, other, len))
            }
        } else {
            missing.push(name.as_str())
        }
    }
    let reason = if common == 0 {
        "No overlapping contigs found".to_string()
    } else if let Some((name, a, b)) = unequal {
        format!("Found contigs with the same name but different lengths:\n  contig reference = {name} / {a}\n  contig reads = {name} / {b}")
    } else if cram && !missing.is_empty() {
        format!("Dictionary reference is missing contigs found in dictionary reads.  Missing contigs: \n {} \n",missing.join(", "))
    } else {
        return Ok(());
    };
    let names = |dict: &Dictionary| {
        dict.iter()
            .map(|(n, _)| n.as_str())
            .collect::<Vec<_>>()
            .join(", ")
    };
    Err(Failure(2,format!("Input files reference and reads have incompatible contigs: {reason}.\n  reference contigs = [{}]\n  reads contigs = [{}]",names(reference),names(&reads.seqs))))
}

type Visit<'a> = dyn FnMut(&mut ReadData, &Header) -> HtsResult<()> + 'a;

fn apply(
    visit: &mut Visit<'_>,
    record: &mut ReadData,
    header: &Header,
    options: &Options<'_>,
) -> HtsResult<()> {
    if !options.disable_all
        && !options.disable_wellformed
        && !crate::wellformed_read_filter::test(record, header)?
    {
        return Ok(());
    }
    for filter in &options.filters {
        if !filter.test(record, header)? {
            return Ok(());
        }
    }
    visit(record, header)
}

pub(crate) fn visit<'a>(args: &'a [String], visitor: &mut Visit<'_>) -> HtsResult<Option<&'a str>> {
    let options = parse_options(args, true)?;
    crate::read_runtime::with_jvm(|env| {
        source::traverse(
            env,
            &options.inputs,
            options.reference,
            Some(&mut |r, h| apply(visitor, r, h, &options)),
        )
        .map(|_| ())
    })?;
    Ok(options.output)
}

pub(crate) fn header_and_output(args: &[String]) -> HtsResult<(Header, &str)> {
    let options = parse_options(args, false)?;
    let output = options
        .output
        .ok_or("Missing required argument --output (-O)")?;
    let header = crate::read_runtime::with_jvm(|env| {
        source::traverse(env, &options.inputs, options.reference, None)
    })?;
    Ok((header, output))
}

pub(crate) fn emit_result(output: Option<&str>, result: &str) -> HtsResult<()> {
    if let Some(output) = output {
        if output.starts_with("file:") {
            crate::read_runtime::with_jvm(|env| {
                crate::optional_text_output::print(env, Some(output), result)
            })?;
        } else {
            fs::write(output, result).map_err(|_| Failure(2, output.into()))?;
        }
    }
    println!("Tool returned:\n{result}");
    Ok(())
}

pub(crate) fn run(
    args: &[String],
    contribution: fn(&mut ReadData) -> HtsResult<u64>,
) -> HtsResult<()> {
    let mut count = 0u64;
    let output = visit(args, &mut |read, _| {
        count += contribution(read)?;
        Ok(())
    })?;
    emit_result(output, &count.to_string())
}
