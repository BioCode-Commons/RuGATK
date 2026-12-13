//! ReferenceWalker FASTA output, including HTSJDK-compatible index and dictionary files.
use crate::{htsjdk_io, io_utils::write_outputs, variant_walker::Interval};
use md5::{Digest, Md5};
use noodles_fasta as fasta;
use std::{
    collections::BTreeMap,
    ffi::{OsStr, OsString},
    fs::{self, File},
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

enum ReferenceInput {
    Htsjdk(PathBuf),
    Native(Box<fasta::io::IndexedReader<fasta::io::BufReader<File>>>),
}

const REFERENCE_CLASS: &str = "org.biocodecommons.rugatk.io.ReferenceInput";

impl ReferenceInput {
    fn open(path: &Path) -> Result<(Self, Dictionary), String> {
        if htsjdk_io::use_htsjdk()? {
            let dictionary = htsjdk_io::with_stream(
                REFERENCE_CLASS,
                &[path.as_os_str(), OsStr::new("dictionary")],
                |reader| {
                    reader
                        .lines()
                        .map(|line| {
                            let line = line.map_err(|e| e.to_string())?;
                            let (name, length) = line
                                .split_once('\t')
                                .ok_or("invalid HTSJDK dictionary row")?;
                            let length = length
                                .parse::<i32>()
                                .map_err(|_| "invalid HTSJDK contig length")?;
                            Ok((name.to_string(), length))
                        })
                        .collect::<Result<Dictionary, String>>()
                },
            )?;
            Ok((Self::Htsjdk(path.to_owned()), dictionary))
        } else {
            let reader = fasta::io::indexed_reader::Builder::default()
                .build_from_path(path)
                .map_err(|e| format!("{}: {e}", path.display()))?;
            let dictionary = reader
                .index()
                .as_ref()
                .iter()
                .map(|r| {
                    let length = i32::try_from(r.length())
                        .map_err(|_| "reference contig exceeds GATK length limit")?;
                    Ok((r.name().to_string(), length))
                })
                .collect::<Result<Dictionary, String>>()?;
            Ok((Self::Native(Box::new(reader)), dictionary))
        }
    }

    fn visit<F>(&mut self, intervals: &[Interval], mut visit: F) -> Result<(), String>
    where
        F: FnMut(&Interval, Vec<u8>) -> Result<(), String>,
    {
        match self {
            Self::Native(reader) => {
                for iv in intervals {
                    let label = format!("{}:{}-{}", iv.contig, iv.start, iv.end);
                    let region = label.parse().map_err(|e| format!("{label}: {e}"))?;
                    let record = reader.query(&region).map_err(|e| e.to_string())?;
                    visit(iv, record.sequence().as_ref().to_vec())?;
                }
            }
            Self::Htsjdk(path) => {
                // Keep the argument list bounded and use one JVM for each batch of slices.
                for batch in intervals.chunks(128) {
                    let mut args = vec![path.as_os_str().to_owned(), OsString::from("slices")];
                    for iv in batch {
                        args.extend([
                            OsString::from(&iv.contig),
                            iv.start.to_string().into(),
                            iv.end.to_string().into(),
                        ]);
                    }
                    let argv = args.iter().map(OsString::as_os_str).collect::<Vec<_>>();
                    htsjdk_io::with_stream(REFERENCE_CLASS, &argv, |reader| {
                        for iv in batch {
                            let mut bases = vec![0; (iv.end - iv.start + 1) as usize];
                            reader
                                .read_exact(&mut bases)
                                .map_err(|e| format!("truncated HTSJDK reference slice: {e}"))?;
                            visit(iv, bases)?;
                        }
                        if !reader.fill_buf().map_err(|e| e.to_string())?.is_empty() {
                            return Err("extra HTSJDK reference bytes".into());
                        }
                        Ok(())
                    })?;
                }
            }
        }
        Ok(())
    }
}

fn query_intervals(opts: &Args, dictionary: &Dictionary) -> Result<Vec<Interval>, String> {
    let mut lengths = BTreeMap::new();
    let mut order = BTreeMap::new();
    for (i, (name, length)) in dictionary.iter().enumerate() {
        if *length <= 0 || lengths.insert(name.clone(), *length).is_some() {
            return Err(format!("invalid reference dictionary entry for {name}"));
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
                intervals.push(Interval::parse(&literal, &lengths)?);
            }
        } else {
            intervals.push(Interval::parse(&spec, &lengths)?);
        }
    }
    intervals.sort_by_key(|i| (order[&i.contig], i.start, i.end));
    let mut merged: Vec<Interval> = Vec::new();
    for iv in intervals {
        if let Some(last) = merged
            .last_mut()
            .filter(|last| last.contig == iv.contig && iv.start <= last.end.saturating_add(1))
        {
            last.end = last.end.max(iv.end);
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

pub(crate) fn generate<P, T>(opts: &Args, prepare: P) -> Result<(), String>
where
    P: FnOnce(&[Interval], &Dictionary) -> Result<T, String>,
    T: FnMut(&Interval, Vec<u8>) -> Result<Vec<u8>, String>,
{
    let (mut reader, reference_dictionary) = ReferenceInput::open(&opts.reference)?;
    if !dict_path(&opts.reference).is_file() && !with_suffix(&opts.reference, ".dict").is_file() {
        return Err(format!(
            "missing reference sequence dictionary for {}",
            opts.reference.display()
        ));
    }
    let intervals = query_intervals(opts, &reference_dictionary)?;
    let mut transform = prepare(&intervals, &reference_dictionary)?;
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
    write_outputs(&[out, &fai, &dict], &inputs, |streams| {
        let [fasta, idx, dictionary] = streams else {
            unreachable!()
        };
        let io_err = |e: std::io::Error| e.to_string();
        dictionary.write_all(b"@HD\tVN:1.6\n").map_err(io_err)?;
        let mut offset = 0u64;
        let mut id = 0;
        reader.visit(&intervals, |iv, mut sequence| {
            id += 1;
            let region_text = format!("{}:{}-{}", iv.contig, iv.start, iv.end);
            if sequence.len() != (iv.end - iv.start + 1) as usize {
                return Err(format!("truncated reference sequence at {region_text}"));
            }
            for b in &mut sequence {
                *b = match b.to_ascii_uppercase() {
                    c @ (b'A' | b'C' | b'G' | b'T' | b'N') => c,
                    b'R' | b'Y' | b'K' | b'M' | b'S' | b'W' | b'B' | b'D' | b'H' | b'V' => b'N',
                    _ => return Err(format!("invalid reference base at {region_text}")),
                };
            }
            let bases = transform(iv, sequence)?;
            if bases.is_empty() || !bases.iter().all(|b| b".ACGTNRYKMSWBDHV".contains(b)) {
                return Err(format!(
                    "empty or invalid output sequence for {region_text}"
                ));
            }
            let header = format!(">{id} {region_text}\n");
            fasta.write_all(header.as_bytes()).map_err(io_err)?;
            offset += header.len() as u64;
            writeln!(
                idx,
                "{id}\t{}\t{offset}\t{}\t{}",
                bases.len(),
                opts.width,
                opts.width + 1
            )
            .map_err(io_err)?;
            writeln!(
                dictionary,
                "@SQ\tSN:{id}\tLN:{}\tM5:{:x}",
                bases.len(),
                Md5::digest(&bases)
            )
            .map_err(io_err)?;
            for line in bases.chunks(opts.width) {
                fasta
                    .write_all(line)
                    .and_then(|_| fasta.write_all(b"\n"))
                    .map_err(io_err)?;
                offset += line.len() as u64 + 1;
            }
            Ok(())
        })?;
        fasta
            .flush()
            .and_then(|_| idx.flush())
            .and_then(|_| dictionary.flush())
            .map_err(io_err)
    })
}

pub fn run(args: &[String]) -> Result<(), String> {
    let opts = Args::parse(args, false)?;
    generate(&opts, |_, _| Ok(|_: &Interval, bases| Ok(bases)))
}
