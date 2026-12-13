//! Local count traversal shared by CountReads and CountBases.

use std::{
    fs::{self, File},
    io::{self, BufRead, BufReader, Read},
    path::{Path, PathBuf},
    process::{Command, Stdio},
};

use noodles_fasta as fasta;
use noodles_sam as sam;
use noodles_util::alignment;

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
}

fn parse_options(args: &[String]) -> Result<Options<'_>, String> {
    let mut options = Options::default();
    let mut args = args.iter().map(String::as_str).peekable();
    while let Some(flag) = args.next() {
        if flag == "--disable-tool-default-read-filters" {
            options.disable_all = match args.peek().copied() {
                Some("true") | Some("false") => args.next() == Some("true"),
                _ => true,
            };
            continue;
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
    Ok(options)
}

fn sequence_dictionary(path: &Path) -> io::Result<Dictionary> {
    let fasta_path = match path.extension().and_then(|s| s.to_str()) {
        Some("gz") => path.with_extension(""),
        _ => PathBuf::from(path),
    };
    let dict_path = fasta_path.with_extension("dict");
    let dict = File::open(&dict_path)
        .map_err(|err| io::Error::new(err.kind(), format!("{}: {err}", dict_path.display())))?;
    let header = sam::io::Reader::new(BufReader::new(dict)).read_header()?;
    Ok(header
        .reference_sequences()
        .iter()
        .map(|(name, record)| (name.to_vec(), record.length().get() as i32))
        .collect())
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
    wellformed: bool,
) -> io::Result<()> {
    if !wellformed || crate::wellformed_read_filter::test(record, header)? {
        visit(record, header, record.bases.len())?;
    }
    Ok(())
}
fn visit_records<R: Read>(
    mut reader: alignment::io::Reader<R>,
    dictionary: Option<&Dictionary>,
    cram: bool,
    wellformed: bool,
    visitor: Option<&mut Visit<'_>>,
) -> io::Result<Header> {
    let source = reader.read_header()?;
    let header = Header::from_noodles(&source);
    if let Some(dictionary) = dictionary {
        validate_dictionary(dictionary, &header, cram)?;
    }
    if let Some(visit) = visitor {
        for record in reader.records(&source) {
            let read = ReadData::from_noodles(record?.as_ref(), &source)?;
            apply(visit, &read, &header, wellformed)?;
        }
    }
    Ok(header)
}

fn visit_htsjdk(
    input: &Path,
    reference: Option<&str>,
    cram: bool,
    wellformed: bool,
    visitor: Option<&mut Visit<'_>>,
) -> io::Result<Header> {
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
                    apply(visit, &read, &header, wellformed)?;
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

fn visit_cram(
    input: &Path,
    reference: &str,
    dictionary: &Dictionary,
    wellformed: bool,
    visitor: Option<&mut Visit<'_>>,
) -> io::Result<Header> {
    // HTSlib streams CRAM records against the indexed reference. All read
    // filters and aggregations run on this same decoded record stream.
    let mode = if visitor.is_some() { "-h" } else { "-H" };
    let mut child = Command::new("samtools")
        .args(["view", "--no-PG", mode, "-T", reference, "--"])
        .arg(input)
        .stdout(Stdio::piped())
        .spawn()
        .map_err(|err| {
            io::Error::new(
                err.kind(),
                format!("CRAM input requires samtools on PATH: {err}"),
            )
        })?;
    let stdout = child.stdout.take().expect("piped stdout");
    let result = alignment::io::Reader::new(stdout)
        .and_then(|reader| visit_records(reader, Some(dictionary), true, wellformed, visitor));
    let status = child.wait()?;
    let header = result?;
    if !status.success() {
        return Err(io::Error::other(format!("samtools exited with {status}")));
    }
    Ok(header)
}

fn traverse(
    options: &Options<'_>,
    input: &Path,
    visitor: Option<&mut Visit<'_>>,
) -> io::Result<Header> {
    let mut file = BufReader::new(File::open(input)?);
    let prefix = file.fill_buf()?;
    let cram = prefix.starts_with(b"CRAM");
    let wellformed = !options.disable_all && !options.disable_wellformed;
    if cram && options.reference.is_none() {
        return Err(io::Error::new(
            io::ErrorKind::InvalidInput,
            "CRAM input requires --reference (-R)",
        ));
    }
    if crate::htsjdk_io::use_htsjdk().map_err(io::Error::other)? {
        return visit_htsjdk(input, options.reference, cram, wellformed, visitor);
    }
    let dictionary = if let Some(reference) = options.reference {
        let dict = sequence_dictionary(Path::new(reference))?;
        fasta::io::indexed_reader::Builder::default().build_from_path(reference)?;

        Some(dict)
    } else {
        None
    };
    if cram {
        return visit_cram(
            input,
            options.reference.unwrap(),
            dictionary.as_ref().unwrap(),
            wellformed,
            visitor,
        );
    }
    let reader = alignment::io::Reader::new(file)?;
    visit_records(reader, dictionary.as_ref(), cram, wellformed, visitor)
}

pub(crate) fn visit<'a>(
    args: &'a [String],
    visitor: &mut Visit<'_>,
) -> Result<Option<&'a str>, String> {
    let options = parse_options(args)?;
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
    let options = parse_options(args)?;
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

#[cfg(test)]
mod record_comparison {
    include!(concat!(
        env!("CARGO_MANIFEST_DIR"),
        "/src/test/rust/org/broadinstitute/hellbender/engine/ReadsPathDataSourceUnitTest.rs"
    ));
}
