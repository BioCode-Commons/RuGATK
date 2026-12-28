//! ReferenceWalker traversal with HTSJDK FASTA input, output, index and dictionary.
#[cfg(feature = "jvm-free")]
#[path = "FastaReferenceMaker/native.rs"]
pub(crate) mod jvm_free;
#[cfg(feature = "jvm-free")]
pub use jvm_free::{run, run_cli, run_os};
#[cfg(not(feature = "jvm-free"))]
pub(crate) use legacy::{Args, Dictionary, FastaError, Traversal, generate};
#[cfg(not(feature = "jvm-free"))]
pub use legacy::{run, run_cli};
#[cfg(not(feature = "jvm-free"))]
mod legacy {
use crate::{
    htsjdk_io, io_utils::write_output_paths, simple_interval::SimpleInterval,
    variant_walker::parse_traversal_interval,
};
#[cfg(feature = "native-genotypes")]
use ruhtsjdk::htsjdk::samtools::reference::ReferenceSequenceFile;
use std::{
    collections::BTreeMap,
    ffi::{OsStr, OsString},
    fs,
    io::{BufRead, Write},
    path::{Path, PathBuf},
};

pub(crate) struct Args {
    pub(crate) reference: PathBuf,
    output: PathBuf,
    intervals: Vec<String>,
    width: usize,
    pub(crate) variants: Option<String>,
    pub(crate) mask: Option<String>,
    pub(crate) mask_priority: bool,
    pub(crate) sample: Option<String>,
}

impl Args {
    pub(crate) fn parse(args: &[String], alternate: bool) -> Result<Self, String> {
        let mut opts = Self {
            reference: PathBuf::new(),
            output: PathBuf::new(),
            intervals: vec![],
            width: 60,
            variants: None,
            mask: None,
            mask_priority: false,
            sample: None,
        };
        let mut args = args.iter().peekable();
        while let Some(arg) = args.next() {
            let (flag, inline) = arg
                .split_once('=')
                .map_or((arg.as_str(), None), |(k, v)| (k, Some(v)));
            if alternate && flag == "--snp-mask-priority" {
                opts.mask_priority = match inline {
                    Some(v) => v.parse().map_err(|_| "expected true or false")?,
                    None if args
                        .peek()
                        .is_some_and(|v| matches!(v.as_str(), "true" | "false")) =>
                    {
                        args.next().unwrap() == "true"
                    }
                    _ => true,
                };
                continue;
            }
            let value = inline
                .or_else(|| args.next().map(String::as_str))
                .filter(|v| !v.is_empty() && !v.starts_with('-'))
                .ok_or_else(|| format!("{flag} requires a value"))?;
            match flag {
                "-R" | "--reference" if opts.reference.as_os_str().is_empty() => {
                    opts.reference = value.into()
                }
                "-O" | "--output" if opts.output.as_os_str().is_empty() => {
                    opts.output = value.into()
                }
                "-L" | "--intervals" => opts.intervals.push(value.into()),
                "--line-width" => {
                    opts.width = value
                        .parse::<usize>()
                        .ok()
                        .filter(|v| *v > 0 && *v <= i32::MAX as usize)
                        .ok_or("line width must be a positive integer")?
                }
                "-V" | "--variant" if alternate && opts.variants.is_none() => {
                    opts.variants = Some(value.into())
                }
                "--snp-mask" if alternate && opts.mask.is_none() => opts.mask = Some(value.into()),
                "--use-iupac-sample" if alternate && opts.sample.is_none() => {
                    opts.sample = Some(value.into())
                }
                _ => return Err(format!("unsupported or duplicate argument {flag}")),
            }
        }
        if opts.reference.as_os_str().is_empty() || opts.output.as_os_str().is_empty() {
            return Err("reference (-R) and FASTA output (-O) are required".into());
        }
        if alternate && opts.variants.is_none() {
            return Err("a variant input (-V) is required".into());
        }
        if opts.mask_priority && opts.mask.is_none() {
            return Err("--snp-mask-priority requires --snp-mask".into());
        }
        Ok(opts)
    }
}

pub(crate) type Dictionary = Vec<(String, i32)>;

enum ReferenceInput<'a> {
    #[cfg(feature = "native-genotypes")]
    Local(Box<dyn ReferenceSequenceFile>),
    Worker(&'a Path),
}

impl<'a> ReferenceInput<'a> {
    fn open(path: &'a Path) -> Result<(Self, Dictionary), FastaError> {
        // An explicit reader owns both operations, even if its path is empty.
        #[cfg(feature = "native-genotypes")]
        if std::env::var_os("RUGATK_REFERENCE_INPUT_BIN").is_none() {
            use crate::reference_context_native::{checkFastaPath, ReferenceContext};
            htsjdk_io::check_io_mode()?;
            let reader = checkFastaPath(path)
                .and_then(|()| ReferenceContext::openIndexedSource(path))
                .map_err(|failure| match failure.0 {
                    2 => FastaError::User(failure.1),
                    _ => FastaError::Other(failure.1),
                })?;
            let dictionary = reader
                .getSequenceDictionary()
                .filter(|d| !d.isEmpty())
                .ok_or("java.lang.IllegalArgumentException: FASTA input must have a dictionary")?
                .getSequences()
                .iter()
                .map(|record| {
                    let name = record.getSequenceName().ok_or("java.lang.NullPointerException")?;
                    Ok((name.to_owned(), record.getSequenceLength()))
                })
                .collect::<Result<Dictionary, &str>>()?;
            return Ok((Self::Local(reader), dictionary));
        }
        let response = htsjdk_io::reference_reader_command()?
            .arg(path)
            .arg("checked-dictionary")
            .output()
            .map_err(|e| e.to_string())?;
        if response.status.code() == Some(2) {
            let reason = String::from_utf8(response.stdout).map_err(|e| e.to_string())?;
            return Err(FastaError::User(reason.trim_end_matches('\n').to_owned()));
        }
        if !response.status.success() {
            return Err(FastaError::Other(
                String::from_utf8_lossy(&response.stderr)
                    .trim_end()
                    .to_owned(),
            ));
        }
        let dictionary = response
            .stdout
            .as_slice()
            .lines()
            .map(|line| {
                let line = line.map_err(|e| e.to_string())?;
                let (name, length) = line
                    .split_once('\t')
                    .ok_or("invalid HTSJDK dictionary row")?;
                let length = length
                    .parse::<i32>()
                    .map_err(|_| "invalid HTSJDK contig length")?;
                Ok((name.to_owned(), length))
            })
            .collect::<Result<Dictionary, String>>()?;
        Ok((Self::Worker(path), dictionary))
    }

    fn visit<F>(self, intervals: &[SimpleInterval], mut visit: F) -> Result<(), String>
    where
        F: FnMut(&SimpleInterval, &mut [u8]) -> Result<(), String>,
    {
        let path = match self {
            #[cfg(feature = "native-genotypes")]
            Self::Local(mut reader) => {
                // Request raw bases in traversal order. Close before the writer
                // finishes, without masking an earlier query or output error.
                let result = intervals.iter().try_for_each(|iv| {
                    let mut sequence = reader
                        .getSubsequenceAt(iv.getContig(), i64::from(iv.getStart()), i64::from(iv.getEnd()))
                        .map_err(|e| e.toString())?
                        .ok_or("java.lang.NullPointerException")?;
                    visit(iv, sequence.getBasesMut())
                });
                let closed = reader.close().map_err(|e| format!("java.io.IOException: {e}"));
                return result.and(closed);
            }
            Self::Worker(path) => path,
        };
        // Bound the external reader's argument list.
        for batch in intervals.chunks(128) {
            let mut args = vec![path.as_os_str().to_owned(), OsString::from("slices")];
            for iv in batch {
                args.extend([
                    OsString::from(iv.getContig()),
                    iv.getStart().to_string().into(),
                    iv.getEnd().to_string().into(),
                ]);
            }
            let argv = args.iter().map(OsString::as_os_str).collect::<Vec<_>>();
            htsjdk_io::with_reference_reader(&argv, |reader| {
                for iv in batch {
                    let mut bases = vec![0; iv.size() as usize];
                    reader
                        .read_exact(&mut bases)
                        .map_err(|e| format!("truncated HTSJDK reference slice: {e}"))?;
                    visit(iv, &mut bases)?;
                }
                if !reader.fill_buf().map_err(|e| e.to_string())?.is_empty() {
                    return Err("extra HTSJDK reference bytes".into());
                }
                Ok(())
            })?;
        }
        Ok(())
    }
}

fn query_intervals(
    opts: &Args,
    dictionary: &Dictionary,
) -> Result<Vec<SimpleInterval>, FastaError> {
    let mut lengths = BTreeMap::new();
    let mut order = BTreeMap::new();
    for (i, (name, length)) in dictionary.iter().enumerate() {
        if *length <= 0 || lengths.insert(name.clone(), *length).is_some() {
            return Err(format!("invalid reference dictionary entry for {name}").into());
        }
        order.insert(name.clone(), i);
    }
    let specs: Vec<_> = if opts.intervals.is_empty() {
        order.keys().cloned().collect()
    } else {
        opts.intervals.clone()
    };
    let mut intervals = Vec::new();
    for spec in specs {
        if spec.ends_with(".bed")
            || spec.ends_with(".interval_list")
            || spec.ends_with(".intervals")
            || spec.ends_with(".list")
        {
            let content = fs::read_to_string(&spec).map_err(|e| format!("{spec}: {e}"))?;
            for line in content
                .lines()
                .map(str::trim)
                .filter(|l| !l.is_empty() && !l.starts_with(['@', '#']))
            {
                let literal = if spec.ends_with(".bed")
                    || spec.ends_with(".interval_list")
                    || line.contains('\t')
                {
                    let mut cols = line.split_whitespace();
                    let contig = cols.next().ok_or("missing interval contig")?;
                    let zero_or_one = cols
                        .next()
                        .ok_or("missing interval start")?
                        .parse::<i32>()
                        .map_err(|_| "invalid interval start")?;
                    let end = cols.next().ok_or("missing interval end")?;
                    let start = zero_or_one
                        .checked_add(i32::from(spec.ends_with(".bed")))
                        .ok_or("interval start overflow")?;
                    format!("{contig}:{start}-{end}")
                } else {
                    line.into()
                };
                intervals.push(parse_traversal_interval(&literal, &lengths)?);
            }
        } else {
            // GenomeLocParser.parseGenomeLoc(String) rejects queries with no matching contig.
            let contig = spec
                .rsplit_once(':')
                .map_or(spec.as_str(), |(name, _)| name);
            if !lengths.contains_key(&spec) && !lengths.contains_key(contig) {
                return Err(FastaError::User(format!("Badly formed genome unclippedLoc: Query interval \"{spec}\" is not valid for this input.")));
            }
            intervals.push(parse_traversal_interval(&spec, &lengths)?);
        }
    }
    intervals.sort_by_key(|i| (order[i.getContig()], i.getStart(), i.getEnd()));
    let mut merged: Vec<SimpleInterval> = Vec::new();
    for iv in intervals {
        if let Some(last) = merged.last_mut().filter(|last| {
            last.getContig() == iv.getContig() && iv.getStart() <= last.getEnd().saturating_add(1)
        }) {
            *last = last.spanWith(Some(&iv)).map_err(String::from)?;
        } else {
            merged.push(iv);
        }
    }
    if merged.is_empty() {
        return Err("no reference bases to traverse".into());
    }
    Ok(merged)
}

fn dict_path(path: &Path) -> PathBuf {
    let stripped = if matches!(
        path.extension().and_then(|s| s.to_str()),
        Some("gz" | "bgz" | "bgzf")
    ) {
        path.with_extension("")
    } else {
        path.to_owned()
    };
    stripped.with_extension("dict")
}

fn with_suffix(path: &Path, suffix: &str) -> PathBuf {
    let mut os = path.as_os_str().to_os_string();
    os.push(suffix);
    os.into()
}

pub(crate) enum FastaError {
    User(String),
    Other(String),
}

impl FastaError {
    pub(crate) fn exit_status(result: Result<(), Self>) -> std::process::ExitCode {
        match result {
            Ok(()) => std::process::ExitCode::SUCCESS,
            Err(FastaError::User(message)) => {
                eprintln!("A USER ERROR has occurred: {message}");
                std::process::ExitCode::from(2)
            }
            Err(FastaError::Other(message)) => {
                eprintln!("{message}");
                std::process::ExitCode::FAILURE
            }
        }
    }

    pub(crate) fn into_message(self) -> String {
        match self {
            Self::User(message) | Self::Other(message) => message,
        }
    }
}

impl From<String> for FastaError {
    fn from(message: String) -> Self {
        Self::Other(message)
    }
}

impl From<&str> for FastaError {
    fn from(message: &str) -> Self {
        Self::Other(message.into())
    }
}

/// FastaReferenceMaker.finalizeSequence() sends the description and bases to
/// FastaReferenceWriter.appendSequence through the HTSJDK output adapter.
#[allow(non_snake_case)]
fn finalizeSequence(stream: &mut dyn Write, description: &str, bases: &[u8]) -> Result<(), String> {
    if bases.is_empty() || !bases.iter().all(|b| b".ACGTNRYKMSWBDHV".contains(b)) {
        return Err(format!(
            "empty or invalid output sequence for {description}"
        ));
    }
    for field in [description.as_bytes(), bases] {
        let length = i32::try_from(field.len())
            .map_err(|_| "FASTA writer record exceeds HTSJDK length limit")?;
        stream
            .write_all(&length.to_be_bytes())
            .and_then(|_| stream.write_all(field))
            .map_err(|e| e.to_string())?;
    }
    Ok(())
}

pub(crate) struct Traversal<T> {
    pub(crate) transform: T,
    // FastaReferenceMaker.advancePosition(SimpleInterval) finalizes the previous sequence.
    // closeTool() closes the writer without finalizing the current sequence after a query error.
    pub(crate) stopped: Option<(usize, String)>,
}

pub(crate) fn generate<P, T>(opts: &Args, prepare: P) -> Result<(), FastaError>
where
    P: FnOnce(&[SimpleInterval], &Dictionary) -> Result<Traversal<T>, FastaError>,
    T: FnMut(&SimpleInterval, &[u8]) -> Result<Option<Vec<u8>>, String>,
{
    let (reader, reference_dictionary) = ReferenceInput::open(&opts.reference)?;
    let intervals = query_intervals(opts, &reference_dictionary)?;
    let Traversal {
        mut transform,
        stopped,
    } = prepare(&intervals, &reference_dictionary)?;
    let intervals = &intervals[..stopped.as_ref().map_or(intervals.len(), |(n, _)| *n)];
    let out = &opts.output;
    if matches!(
        out.extension().and_then(|s| s.to_str()),
        Some("gz" | "bgz" | "bgzf" | "gzip")
    ) {
        return Err("compressed FASTA output is unsupported".into());
    }
    let fai = with_suffix(out, ".fai");
    let dict = dict_path(out);
    if &dict == out || &fai == out {
        return Err("output FASTA must have a FASTA filename".into());
    }
    let mut inputs = vec![
        opts.reference.clone(),
        dict_path(&opts.reference),
        with_suffix(&opts.reference, ".dict"),
        with_suffix(&opts.reference, ".fai"),
        with_suffix(&opts.reference, ".gzi"),
    ];
    for path in opts.variants.iter().chain(&opts.mask).map(Path::new) {
        inputs.extend([
            path.to_owned(),
            with_suffix(path, ".idx"),
            with_suffix(path, ".tbi"),
        ]);
    }
    inputs.extend(
        opts.intervals
            .iter()
            .map(PathBuf::from)
            .filter(|p| p.is_file()),
    );
    write_output_paths(&[out, &fai, &dict], &inputs, |paths| {
        let width = opts.width.to_string();
        let count = intervals.len().to_string();
        let args = [
            paths[0].as_os_str(),
            paths[1].as_os_str(),
            paths[2].as_os_str(),
            OsStr::new(&width),
            OsStr::new(&count),
        ];
        htsjdk_io::with_reference_writer(&args, |stream| {
            reader.visit(intervals, |iv, sequence| {
                let region_text = iv.toString();
                if sequence.len() != iv.size() as usize {
                    return Err(format!("truncated reference sequence at {region_text}"));
                }
                for b in sequence.iter_mut() {
                    *b = match b.to_ascii_uppercase() {
                        c @ (b'A' | b'C' | b'G' | b'T' | b'N') => c,
                        b'R' | b'Y' | b'K' | b'M' | b'S' | b'W' | b'B' | b'D' | b'H' | b'V' => b'N',
                        _ => return Err(format!("invalid reference base at {region_text}")),
                    };
                }
                let replacement = transform(iv, sequence)?;
                finalizeSequence(stream, &region_text, replacement.as_deref().unwrap_or(sequence))
            })
        })
    })?;
    if let Some((_, reason)) = stopped {
        Err(FastaError::User(reason))
    } else {
        Ok(())
    }
}

fn generate_reference(args: &[String]) -> Result<(), FastaError> {
    let opts = Args::parse(args, false)?;
    generate(&opts, |_, _| {
        Ok(Traversal {
            transform: |_: &SimpleInterval, _: &[u8]| Ok(None),
            stopped: None,
        })
    })
}

pub fn run(args: &[String]) -> Result<(), String> {
    generate_reference(args).map_err(FastaError::into_message)
}

pub fn run_cli(args: &[String]) -> std::process::ExitCode {
    FastaError::exit_status(generate_reference(args))
}
}
