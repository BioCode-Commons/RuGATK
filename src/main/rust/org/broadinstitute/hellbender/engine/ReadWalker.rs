//! Traverse local alignments decoded by HTSJDK.

use std::{
    fs::{self, File},
    io::{self, BufRead, BufReader},
    path::Path,
};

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
use source::{Dictionary, Header, ReadData};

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

fn validate_dictionary(reference: &Dictionary, reads: &Header, cram: bool) -> io::Result<()> {
    let mut common = 0;
    for (name, length, _) in &reads.seqs {
        match reference.get(name) {
            Some(reference_length) if reference_length == length => common += 1,
            Some(_) => return Err(source::invalid("sequence length mismatch with reference")),
            None if cram => return Err(source::invalid("reference is missing a CRAM sequence")),
            None => {}
        }
    }
    if common == 0 {
        return Err(source::invalid("no common reference sequences"));
    }
    Ok(())
}

type Visit<'a> = dyn FnMut(&ReadData, &Header, usize) -> io::Result<()> + 'a;

fn apply(
    visit: &mut Visit<'_>,
    record: &ReadData,
    header: &Header,
    options: &Options<'_>,
) -> io::Result<()> {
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
    visit(record, header, record.bases.len())
}

fn traverse(
    options: &Options<'_>,
    input: &Path,
    visitor: Option<&mut Visit<'_>>,
) -> io::Result<Header> {
    let reference = options.reference;
    let cram = BufReader::new(File::open(input)?)
        .fill_buf()?
        .starts_with(b"CRAM");
    if cram && reference.is_none() {
        return Err(io::Error::new(
            io::ErrorKind::InvalidInput,
            "CRAM input requires --reference (-R)",
        ));
    }
    let mode = if visitor.is_some() {
        "records"
    } else {
        "header"
    };
    let args = [
        input.as_os_str(),
        std::ffi::OsStr::new(reference.unwrap_or("")),
        std::ffi::OsStr::new(mode),
    ];
    crate::htsjdk_io::with_stream("org.biocodecommons.rugatk.io.ReadInput", &args, |reader| {
        let parse = || -> io::Result<Header> {
            let (header, dictionary) = source::wire_header(reader)?;
            if reference.is_some() {
                validate_dictionary(&dictionary, &header, cram)?;
            } else if !dictionary.is_empty() {
                return Err(source::invalid("unexpected HTSJDK reference dictionary"));
            }
            if let Some(visit) = visitor {
                while let Some(packet) = source::packet(reader)? {
                    let read = source::wire_record(&packet)?;
                    apply(visit, &read, &header, options)?;
                }
            } else if source::packet(reader)?.is_some() {
                return Err(source::invalid(
                    "unexpected record after a header-only request",
                ));
            }
            if !reader.fill_buf()?.is_empty() {
                return Err(source::invalid("trailing bytes after HTSJDK terminator"));
            }
            Ok(header)
        };
        parse().map_err(|e| e.to_string())
    })
    .map_err(io::Error::other)
}

pub(crate) fn visit<'a>(
    args: &'a [String],
    visitor: &mut Visit<'_>,
) -> Result<Option<&'a str>, String> {
    let options = parse_options(args, true)?;
    let mut first_header: Option<Header> = None;
    for &path in &options.inputs {
        let header = traverse(&options, Path::new(path), Some(visitor))
            .map_err(|err| format!("{path}: {err}"))?;
        if let Some(first) = &first_header {
            if !first
                .seqs
                .iter()
                .map(|(name, len, _)| (name, len))
                .eq(header.seqs.iter().map(|(name, len, _)| (name, len)))
            {
                return Err(
                    "Multiple inputs currently require identical contig names, lengths and order"
                        .into(),
                );
            }
        } else {
            first_header = Some(header);
        }
    }
    Ok(options.output)
}

pub(crate) fn header_and_output(args: &[String]) -> Result<(Header, &str), String> {
    let options = parse_options(args, false)?;
    let output = options
        .output
        .ok_or("Missing required argument --output (-O)")?;
    let [path] = options.inputs.as_slice() else {
        return Err("GetSampleName currently requires a single input".into());
    };
    let header =
        traverse(&options, Path::new(path), None).map_err(|err| format!("{path}: {err}"))?;
    Ok((header, output))
}

pub(crate) fn emit_result(output: Option<&str>, result: &str) -> Result<(), String> {
    if let Some(output) = output {
        fs::write(output, result).map_err(|err| format!("{output}: {err}"))?;
    }
    println!("Tool returned:\n{result}");
    Ok(())
}

pub(crate) fn run(args: &[String], contribution: fn(usize) -> u64) -> Result<(), String> {
    let mut count = 0u64;
    let output = visit(args, &mut |_, _, length| {
        count += contribution(length);
        Ok(())
    })?;
    emit_result(output, &count.to_string())
}
