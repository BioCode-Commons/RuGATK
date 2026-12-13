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

fn sequence_dictionary(path: &Path) -> io::Result<sam::Header> {
    let fasta_path = match path.extension().and_then(|s| s.to_str()) {
        Some("gz") => path.with_extension(""),
        _ => PathBuf::from(path),
    };
    let dict_path = fasta_path.with_extension("dict");
    let dict = File::open(&dict_path)
        .map_err(|err| io::Error::new(err.kind(), format!("{}: {err}", dict_path.display())))?;
    sam::io::Reader::new(BufReader::new(dict)).read_header()
}

fn validate_dictionary(reference: &sam::Header, reads: &sam::Header, cram: bool) -> io::Result<()> {
    let contigs = reference.reference_sequences();
    let mut in_common = 0;
    for (name, seq) in reads.reference_sequences() {
        match contigs.get(name) {
            Some(reference_seq) if reference_seq.length() == seq.length() => in_common += 1,
            Some(_) => {
                return Err(io::Error::new(
                    io::ErrorKind::InvalidData,
                    format!("Sequence length mismatch for {name}"),
                ))
            }
            None if cram => {
                return Err(io::Error::new(
                    io::ErrorKind::InvalidData,
                    format!("Reference is missing CRAM sequence {name}"),
                ))
            }
            None => {}
        }
    }
    if in_common == 0 {
        return Err(io::Error::new(
            io::ErrorKind::InvalidData,
            "No common reference sequences",
        ));
    }
    Ok(())
}

type Visit<'a> = dyn FnMut(&dyn sam::alignment::Record, &sam::Header, usize) -> io::Result<()> + 'a;

fn visit_records<R: Read>(
    mut reader: alignment::io::Reader<R>,
    dictionary: Option<&sam::Header>,
    cram: bool,
    wellformed: bool,
    visitor: Option<&mut Visit<'_>>,
) -> io::Result<sam::Header> {
    let header = reader.read_header()?;
    if let Some(dictionary) = dictionary {
        validate_dictionary(dictionary, &header, cram)?;
    }
    if let Some(visit) = visitor {
        for record in reader.records(&header) {
            let record = record?;
            let length = record.sequence().len();
            if !wellformed || crate::wellformed_read_filter::test(record.as_ref(), &header, length)?
            {
                visit(record.as_ref(), &header, length)?;
            }
        }
    }
    Ok(header)
}

fn visit_cram(
    input: &Path,
    reference: &str,
    dictionary: &sam::Header,
    wellformed: bool,
    visitor: Option<&mut Visit<'_>>,
) -> io::Result<sam::Header> {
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
) -> io::Result<sam::Header> {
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
    let dictionary = if let Some(reference) = options.reference {
        let dict = sequence_dictionary(Path::new(reference))?;
        fasta::io::indexed_reader::Builder::default().build_from_path(reference)?;
        if cram {
            return visit_cram(input, reference, &dict, wellformed, visitor);
        }
        Some(dict)
    } else {
        None
    };
    let reader = alignment::io::Reader::new(file)?;
    visit_records(reader, dictionary.as_ref(), cram, wellformed, visitor)
}

pub(crate) fn visit<'a>(
    args: &'a [String],
    visitor: &mut Visit<'_>,
) -> Result<Option<&'a str>, String> {
    let options = parse_options(args)?;
    let mut first_header: Option<sam::Header> = None;
    for &path in &options.inputs {
        let header = traverse(&options, Path::new(path), Some(visitor))
            .map_err(|err| format!("{path}: {err}"))?;
        if let Some(first) = &first_header {
            if !first
                .reference_sequences()
                .iter()
                .map(|(name, seq)| (name, seq.length()))
                .eq(header
                    .reference_sequences()
                    .iter()
                    .map(|(name, seq)| (name, seq.length())))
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

pub(crate) fn header_and_output(args: &[String]) -> Result<(sam::Header, &str), String> {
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
