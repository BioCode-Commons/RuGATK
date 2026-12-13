//! Shared local VCF input and argument handling for native variant walkers.
use crate::htsjdk_io;
use flate2::read::MultiGzDecoder;
use std::collections::{BTreeMap, HashSet};
use std::ffi::OsStr;
use std::fs::{self, File};
use std::io::{BufRead, BufReader};
pub(crate) const SITE_COLUMNS: [&str; 8] = [
    "#CHROM", "POS", "ID", "REF", "ALT", "QUAL", "FILTER", "INFO",
];

#[derive(Default)]
pub(crate) struct Options {
    pub(crate) input: Option<String>,
    pub(crate) output: Option<String>,
    pub(crate) site: Vec<String>,
    pub(crate) genotype: Vec<String>,
    intervals: Vec<String>,
    pub(crate) raw: bool,
    pub(crate) split: bool,
    pub(crate) molten: bool,
    pub(crate) strict: bool,
}

impl Options {
    pub(crate) fn parse(args: &[String], table: bool) -> Result<Self, String> {
        let mut opts = Self::default();
        let mut args = args.iter().peekable();
        while let Some(arg) = args.next() {
            let (name, inline) = arg
                .split_once('=')
                .map_or((arg.as_str(), None), |(k, v)| (k, Some(v)));
            match name {
                "-V" | "--variant" | "-O" | "--output" => {
                    let value = inline
                        .or_else(|| args.next().map(String::as_str))
                        .filter(|v| !v.is_empty() && !v.starts_with('-'))
                        .ok_or_else(|| format!("{name} requires a file"))?;
                    let slot = if matches!(name, "-V" | "--variant") {
                        &mut opts.input
                    } else {
                        &mut opts.output
                    };
                    if slot.replace(value.to_string()).is_some() {
                        return Err(format!("duplicate {name}"));
                    }
                }
                "-L" | "--intervals" => {
                    let interval = inline
                        .or_else(|| args.next().map(String::as_str))
                        .filter(|v| !v.is_empty() && !v.starts_with('-'))
                        .ok_or_else(|| format!("{name} requires an interval"))?;
                    opts.intervals.push(interval.into());
                }
                "-F" | "--fields" | "-GF" | "--genotype-fields" if table => {
                    let field = inline
                        .or_else(|| args.next().map(String::as_str))
                        .filter(|v| !v.is_empty() && !v.starts_with('-'))
                        .ok_or_else(|| format!("{name} requires a field"))?;
                    if matches!(name, "-F" | "--fields") {
                        opts.site.push(field.into());
                    } else {
                        opts.genotype.push(field.into());
                    }
                }
                "--show-filtered"
                | "-raw"
                | "--split-multi-allelic"
                | "-SMA"
                | "--moltenize"
                | "-moltenize"
                | "--error-if-missing-data"
                | "-EMD"
                    if table =>
                {
                    let value = match inline {
                        Some(v) => v
                            .parse::<bool>()
                            .map_err(|_| format!("{name} expects true or false"))?,
                        None if args
                            .peek()
                            .is_some_and(|v| matches!(v.as_str(), "true" | "false")) =>
                        {
                            args.next().unwrap() == "true"
                        }
                        None => true,
                    };
                    match name {
                        "--show-filtered" | "-raw" => opts.raw = value,
                        "--split-multi-allelic" | "-SMA" => opts.split = value,
                        "--error-if-missing-data" | "-EMD" => opts.strict = value,
                        _ => opts.molten = value,
                    }
                }
                _ => return Err(format!("unsupported argument {name}")),
            }
        }
        if opts.input.is_none() {
            return Err("missing -V/--variant".into());
        }
        if table && opts.output.is_none() {
            return Err("VariantsToTable requires -O/--output".into());
        }
        Ok(opts)
    }
}

pub(crate) struct Interval {
    pub(crate) contig: String,
    pub(crate) start: i32,
    pub(crate) end: i32,
}
impl Interval {
    pub(crate) fn parse(spec: &str, lengths: &BTreeMap<String, i32>) -> Result<Self, String> {
        if let Some(length) = lengths.get(spec) {
            if *length == 0 {
                return Err(format!("unknown length for interval {spec}"));
            }
            return Ok(Self {
                contig: spec.to_string(),
                start: 1,
                end: *length,
            });
        }
        let (contig, bounds) = spec
            .rsplit_once(':')
            .ok_or_else(|| format!("unknown contig or unsupported interval file {spec}"))?;
        let length = lengths
            .get(contig)
            .ok_or_else(|| format!("unknown contig {contig}"))?;
        let coordinate = |v: &str| {
            v.replace(',', "")
                .parse::<i32>()
                .map_err(|_| format!("invalid interval {spec}"))
        };
        let (start, end) = if let Some((start, end)) = bounds.split_once('-') {
            (coordinate(start)?, coordinate(end)?)
        } else if let Some(start) = bounds.strip_suffix('+') {
            (coordinate(start)?, *length)
        } else {
            let pos = coordinate(bounds)?;
            (pos, pos)
        };
        if start < 1 || start > end || end > *length {
            return Err(format!("interval outside contig or reversed: {spec}"));
        }
        Ok(Self {
            contig: contig.into(),
            start,
            end,
        })
    }
}

pub(crate) struct Header {
    htsjdk: bool,
    pub(crate) lengths: BTreeMap<String, i32>,
    intervals: Vec<Interval>,
    pub(crate) info: Vec<(String, bool)>,
    pub(crate) format: Vec<String>,
    pub(crate) samples: Vec<String>,
}

impl Header {
    pub(crate) fn overlaps(&self, record: &Record<'_>) -> bool {
        if self.intervals.is_empty() {
            return true;
        }
        let end = record.end;
        self.intervals
            .iter()
            .any(|i| record.columns[0] == i.contig && i.start <= end && record.pos <= i.end)
    }
}

fn read_header(reader: &mut dyn BufRead, htsjdk: bool) -> Result<Header, String> {
    let mut lines = reader.lines();
    let version = lines
        .next()
        .ok_or("empty VCF")?
        .map_err(|e| e.to_string())?;
    if !matches!(
        version.as_str(),
        "##fileformat=VCFv4.0" | "##fileformat=VCFv4.1" | "##fileformat=VCFv4.2"
    ) {
        return Err(format!(
            "unsupported VCF format header {version:?}; this port reads VCFv4.0 through VCFv4.2"
        ));
    }
    let mut header = Header {
        htsjdk,
        lengths: BTreeMap::new(),
        intervals: Vec::new(),
        info: Vec::new(),
        format: Vec::new(),
        samples: Vec::new(),
    };
    for line in lines {
        let line = line.map_err(|e| e.to_string())?;
        if line.starts_with("##fileformat=") {
            return Err("VCF header contains a second fileformat declaration".into());
        }
        if line.starts_with("##contig=") {
            let attrs = meta_fields(&line)?;
            let id = attrs.get("ID").ok_or("missing contig ID")?;
            let length = attrs
                .get("length")
                .map(|v| v.parse::<i32>())
                .transpose()
                .map_err(|_| format!("invalid contig length for {id}"))?
                .unwrap_or(0);
            if length < 0 || header.lengths.insert(id.clone(), length).is_some() {
                return Err(format!("duplicate contig or invalid length for {id}"));
            }
        } else if line.starts_with("##INFO=") || line.starts_with("##FORMAT=") {
            let attrs = meta_fields(&line)?;
            let id = attrs
                .get("ID")
                .ok_or_else(|| format!("missing metadata ID: {line}"))?;
            if line.starts_with("##INFO=") {
                if !header.info.iter().any(|(k, _)| k == id) {
                    header
                        .info
                        .push((id.clone(), attrs.get("Type").is_some_and(|v| v == "Flag")));
                }
            } else if !header.format.contains(id) {
                header.format.push(id.clone());
            }
        } else if !line.starts_with("##") {
            let fields: Vec<_> = line.trim_end_matches('\t').split('\t').collect();
            if fields.len() < 8
                || fields[..8] != SITE_COLUMNS
                || (fields.len() > 8 && (fields[8] != "FORMAT" || fields.len() == 9))
            {
                return Err("invalid #CHROM header".into());
            }
            let mut seen = HashSet::new();
            for sample in fields.iter().skip(9) {
                if sample.is_empty() || !seen.insert(*sample) {
                    return Err("empty or duplicate VCF sample name".into());
                }
                header.samples.push((*sample).into());
            }
            return Ok(header);
        }
    }
    Err("missing #CHROM header".into())
}

fn meta_fields(line: &str) -> Result<BTreeMap<String, String>, String> {
    let raw = line
        .split_once("=<")
        .and_then(|(_, s)| s.strip_suffix('>'))
        .ok_or("invalid VCF metadata")?;
    let mut out = BTreeMap::new();
    let mut start = 0;
    let mut quoted = false;
    let mut escaped = false;
    for (i, c) in raw.char_indices().chain(std::iter::once((raw.len(), ','))) {
        match c {
            _ if escaped => escaped = false,
            '\\' if quoted => escaped = true,
            '"' => quoted = !quoted,
            ',' if !quoted => {
                let (k, v) = raw[start..i]
                    .split_once('=')
                    .ok_or("invalid VCF metadata field")?;
                out.insert(k.to_string(), v.trim_matches('"').to_string());
                start = i + 1;
            }
            _ => {}
        }
    }
    if quoted {
        return Err("unterminated quoted VCF metadata".into());
    }
    Ok(out)
}

pub(crate) fn open_vcf(
    path: &str,
    require_index: bool,
) -> Result<(Box<dyn BufRead>, Header), String> {
    let lower = path.to_ascii_lowercase();
    let compressed = [".gz", ".gzip", ".bgz", ".bgzf"]
        .iter()
        .any(|suffix| lower.ends_with(suffix));
    let htsjdk = htsjdk_io::use_htsjdk()?;
    let mut reader: Box<dyn BufRead> = if htsjdk {
        let index = if require_index || compressed {
            "true"
        } else {
            "false"
        };
        let mut stream = htsjdk_io::open_stream(
            "org.biocodecommons.rugatk.io.VariantInput",
            &[OsStr::new(path), OsStr::new(index)],
        )?;
        let mut signature = String::new();
        stream
            .read_line(&mut signature)
            .map_err(|e| e.to_string())?;
        if signature.trim_end() != "RuGATK-HTSJDK-variant-1" {
            return Err("invalid HTSJDK variant transport signature".into());
        }
        Box::new(stream)
    } else {
        if compressed && !std::path::Path::new(&format!("{path}.tbi")).is_file() {
            return Err(format!(
                "a tabix index is required for block-compressed input {path}"
            ));
        }
        let mut file = BufReader::new(File::open(path).map_err(|e| format!("{path}: {e}"))?);
        if file
            .fill_buf()
            .map_err(|e| e.to_string())?
            .starts_with(&[0x1f, 0x8b])
        {
            Box::new(BufReader::new(MultiGzDecoder::new(file)))
        } else {
            Box::new(file)
        }
    };
    let header = read_header(&mut *reader, htsjdk)?;
    Ok((reader, header))
}

pub(crate) struct Record<'a> {
    pub(crate) htsjdk: bool,
    pub(crate) columns: Vec<&'a str>,
    pub(crate) pos: i32,
    pub(crate) end: i32,
    pub(crate) reference: String,
    pub(crate) alts: Vec<String>,
    pub(crate) qual: f64,
    pub(crate) info: BTreeMap<&'a str, &'a str>,
}

pub(crate) fn symbolic(allele: &str) -> bool {
    allele.len() > 1
        && (allele.starts_with('<')
            || allele.ends_with('>')
            || allele.contains(['[', ']'])
            || allele.starts_with('.')
            || allele.ends_with('.'))
}

fn sequence(allele: &str) -> bool {
    !allele.is_empty()
        && allele
            .bytes()
            .all(|b| matches!(b.to_ascii_uppercase(), b'A' | b'C' | b'G' | b'T' | b'N'))
}

impl<'a> Record<'a> {
    pub(crate) fn parse(line: &'a str, header: &Header) -> Result<Self, String> {
        let columns: Vec<_> = line.split('\t').collect();
        let width = if header.samples.is_empty() {
            8
        } else {
            9 + header.samples.len()
        };
        if columns.len() != width || columns[..8].contains(&"") {
            return Err("unexpected VCF columns".into());
        }
        let pos = columns[1]
            .parse::<i32>()
            .map_err(|_| "invalid VCF position")?;
        if pos < 1 || !sequence(columns[3]) {
            return Err("invalid VCF position or REF".into());
        }
        let reference = columns[3].to_ascii_uppercase();
        let mut alts = Vec::new();
        if columns[4] != "." {
            for alt in columns[4].split(',') {
                let value = if symbolic(alt) {
                    alt.to_string()
                } else if sequence(alt) || alt == "*" {
                    alt.to_ascii_uppercase()
                } else {
                    return Err(format!("invalid ALT: {alt}"));
                };
                if value == reference || alts.contains(&value) {
                    return Err("duplicate VCF allele".into());
                }
                alts.push(value);
            }
        }
        let qual = if header.htsjdk {
            columns[5]
                .parse::<f64>()
                .map_err(|_| "invalid HTSJDK QUAL")?
        } else {
            match columns[5] {
                "." => -10.0,
                text => {
                    let q = text.parse::<f64>().map_err(|_| "invalid QUAL")?;
                    if q < 0.0 && (q + 1.0).abs() < 0.00005 {
                        -10.0
                    } else if q < 0.0 {
                        return Err("invalid QUAL".into());
                    } else {
                        (q / -10.0) * -10.0 + 0.0
                    }
                }
            }
        };
        if columns[6] == "0" {
            return Err("invalid VCF4 filter".into());
        }
        let mut info = BTreeMap::new();
        if columns[7] != "." {
            if columns[7].contains(' ') {
                return Err("space within INFO".into());
            }
            for field in columns[7].split(';').filter(|v| !v.is_empty()) {
                let (key, value) = field.split_once('=').unwrap_or((field, ""));
                let kind = header
                    .info
                    .iter()
                    .find(|(id, _)| id == key)
                    .map(|(_, flag)| *flag);
                if kind == Some(true) && value == "0" {
                    continue;
                }
                let value = if !value.is_empty() {
                    value
                } else if field.contains('=') || kind == Some(false) {
                    "."
                } else {
                    "true"
                };
                info.insert(key, value);
            }
        }
        let end = if let Some(value) = info.get("END") {
            value.parse::<i32>().map_err(|_| "invalid INFO/END")?
        } else {
            let span = i32::try_from(reference.len() - 1).map_err(|_| "REF length overflow")?;
            pos.checked_add(span)
                .ok_or("reference coordinate overflow")?
        };
        if end < pos {
            return Err("INFO/END precedes POS".into());
        }
        Ok(Self {
            htsjdk: header.htsjdk,
            columns,
            pos,
            end,
            reference,
            alts,
            qual,
            info,
        })
    }

    pub(crate) fn variant_type(&self) -> &'static str {
        let mut types = self.alts.iter().map(|a| {
            if symbolic(a) {
                "SYMBOLIC"
            } else if a.len() != self.reference.len() {
                "INDEL"
            } else if a.len() == 1 {
                "SNP"
            } else {
                "MNP"
            }
        });
        let first = types.next().unwrap_or("NO_VARIATION");
        if types.any(|t| t != first) {
            "MIXED"
        } else {
            first
        }
    }

    pub(crate) fn format_value(&self, sample: usize, key: &str) -> Option<&str> {
        let fields = self.columns.get(8)?;
        let index = fields.split(':').position(|v| v == key)?;
        self.columns[9 + sample]
            .split(':')
            .nth(index)
            .filter(|value| !(self.htsjdk && key == "GT" && *value == "~"))
    }

    pub(crate) fn genotype(&self, sample: usize) -> Result<Vec<Option<usize>>, String> {
        let Some(gt) = self.format_value(sample, "GT") else {
            return Ok(Vec::new());
        };
        gt.split(['|', '/'])
            .map(|v| {
                if v == "." {
                    return Ok(None);
                }
                let i = v
                    .parse::<usize>()
                    .map_err(|_| "invalid GT allele".to_string())?;
                if i > self.alts.len() {
                    Err(format!("unknown GT allele {i}"))
                } else {
                    Ok(Some(i))
                }
            })
            .collect()
    }

    pub(crate) fn genotype_counts(&self, header: &Header) -> Result<[usize; 4], String> {
        let mut counts = [0; 4]; // het, hom-ref, hom-alt, no-call
        for i in 0..header.samples.len() {
            let gt = self.genotype(i)?;
            if gt.is_empty() {
                continue;
            }
            if gt.iter().all(Option::is_none) {
                counts[3] += 1;
            } else if gt.iter().all(Option::is_some) {
                if gt.iter().any(|a| a != &gt[0]) {
                    counts[0] += 1;
                } else if gt[0] == Some(0) {
                    counts[1] += 1;
                } else {
                    counts[2] += 1;
                }
            }
        }
        Ok(counts)
    }
}

pub(crate) fn open_input(opts: &Options) -> Result<(Box<dyn BufRead>, Header), String> {
    let input = opts.input.as_deref().unwrap();
    let (reader, mut header) = open_vcf(input, !opts.intervals.is_empty())?;
    if !opts.intervals.is_empty() {
        if !header.htsjdk
            && ![".idx", ".tbi"]
                .iter()
                .any(|suffix| std::path::Path::new(&format!("{input}{suffix}")).is_file())
        {
            return Err(format!(
                "an index is required for interval queries on {input}"
            ));
        }
        header.intervals = opts
            .intervals
            .iter()
            .map(|i| Interval::parse(i, &header.lengths))
            .collect::<Result<_, _>>()?;
    }
    if let Some(output) = opts.output.as_deref() {
        if fs::canonicalize(output)
            .ok()
            .is_some_and(|p| Some(p) == fs::canonicalize(input).ok())
        {
            return Err("input and output refer to the same file".into());
        }
    }
    Ok((reader, header))
}
