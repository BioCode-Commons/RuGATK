//! Port of org.broadinstitute.hellbender.tools.walkers.variantutils.VariantsToTable.
use crate::io_utils::write_outputs;
use crate::variant_walker::{open_input, symbolic, Header, Options, Record, SITE_COLUMNS};
use std::collections::{BTreeSet, HashSet};
use std::{
    io::{self, BufRead, Write},
    path::{Path, PathBuf},
};
fn java_double(value: f64) -> Result<String, String> {
    // JDK 17's FloatingDecimal may emit a longer mantissa than a shortest-roundtrip
    // conversion for very large integral doubles and subnormals.
    if value.is_subnormal() || (value.is_finite() && value.abs() > 9_007_199_254_740_992.0) {
        return Err("JDK 17 rendering of extreme QUAL values is unsupported".into());
    }
    if value.is_infinite() {
        return Ok(if value.is_sign_negative() {
            "-Infinity"
        } else {
            "Infinity"
        }
        .into());
    }
    if value.is_nan() {
        return Ok("NaN".into());
    }
    Ok(if value != 0.0 && !(0.001..1e7).contains(&value.abs()) {
        let s = format!("{value:e}");
        let (m, e) = s.split_once('e').unwrap();
        format!("{m}{}E{e}", if m.contains('.') { "" } else { ".0" })
    } else {
        let s = value.to_string();
        if s.contains('.') {
            s
        } else {
            format!("{s}.0")
        }
    })
}

fn missing(key: &str, strict: bool) -> Result<String, String> {
    if strict {
        Err(format!("missing field {key}"))
    } else {
        Ok("NA".into())
    }
}

fn split_value(value: &str, alt: Option<usize>, count: usize) -> String {
    if let Some(i) = alt {
        if count > 1 && value.split(',').count() == count {
            return value.split(',').nth(i).unwrap().into();
        }
    }
    value.into()
}

fn site_value(
    rec: &Record<'_>,
    h: &Header,
    key: &str,
    alt: Option<usize>,
    strict: bool,
) -> Result<String, String> {
    let value = match key {
        "CHROM" => rec.columns[0].into(),
        "POS" => rec.pos.to_string(),
        "ID" => rec.columns[2].into(),
        "REF" => rec.reference.clone(),
        "ALT" => match alt {
            Some(i) => rec.alts[i].clone(),
            None if rec.alts.is_empty() => ".".into(),
            None => rec.alts.join(","),
        },
        "QUAL" if rec.htsjdk => rec.columns[5].into(),
        "QUAL" => java_double(rec.qual)?,
        "FILTER" => match rec.columns[6] {
            "." | "PASS" => "PASS".into(),
            filters if rec.htsjdk => filters.replace(';', ","),
            filters => java_filter_order(filters),
        },
        "TYPE" => rec.variant_type().into(),
        "MULTI-ALLELIC" => (rec.alts.len() > 1).to_string(),
        "EVENTLENGTH" => {
            let mut max = 0isize;
            for a in &rec.alts {
                let len = if symbolic(a) { 0 } else { a.len() };
                let delta = len as isize - rec.reference.len() as isize;
                if delta.abs() > max.abs() {
                    max = delta;
                }
            }
            max.to_string()
        }
        "TRANSITION" if rec.variant_type() == "SNP" && rec.alts.len() == 1 => {
            if matches!(
                (rec.reference.as_str(), rec.alts[0].as_str()),
                ("A", "G") | ("G", "A") | ("C", "T") | ("T", "C")
            ) {
                "1".into()
            } else {
                "0".into()
            }
        }
        "TRANSITION" => "-1".into(),
        "SAMPLE_NAME" => h
            .samples
            .first()
            .ok_or("no samples for SAMPLE_NAME")?
            .clone(),
        "NSAMPLES" => h.samples.len().to_string(),
        "HET" | "HOM-REF" | "HOM-VAR" | "NO-CALL" | "VAR" | "NCALLED" => {
            let n = rec.genotype_counts(h)?;
            match key {
                "HET" => n[0],
                "HOM-REF" => n[1],
                "HOM-VAR" => n[2],
                "NO-CALL" => n[3],
                "VAR" => n[0] + n[2],
                _ => h.samples.len() - n[3],
            }
            .to_string()
        }
        _ if rec.info.contains_key(key) => split_value(rec.info[key], alt, rec.alts.len()),
        _ if key.ends_with('*') => {
            let prefix = &key[..key.len() - 1];
            let vals: BTreeSet<_> = rec
                .info
                .iter()
                .filter(|(k, _)| k.starts_with(prefix))
                .map(|(_, v)| {
                    if v.contains(',') {
                        format!("[{}]", v.replace(',', ", "))
                    } else {
                        v.to_string()
                    }
                })
                .collect();
            if vals.is_empty() {
                "NA".into()
            } else {
                vals.into_iter().collect::<Vec<_>>().join(",")
            }
        }
        _ => return missing(key, strict),
    };
    Ok(value)
}

// HTSJDK builds this set with Java HashSet(Collection). Iteration visits buckets in index order.
fn java_filter_order(raw: &str) -> String {
    let mut filters = raw.split(';').collect::<Vec<_>>();
    let capacity = ((filters.len() as f32 / 0.75 + 1.0) as usize)
        .next_power_of_two()
        .max(16);
    filters.sort_by_key(|s| {
        let hash = s
            .encode_utf16()
            .fold(0u32, |h, c| h.wrapping_mul(31).wrapping_add(c as u32));
        (hash ^ (hash >> 16)) as usize & (capacity - 1)
    });
    let mut seen = HashSet::new();
    filters.retain(|s| seen.insert(*s));
    filters.join(",")
}

fn genotype_value(
    rec: &Record<'_>,
    sample: usize,
    key: &str,
    alt: Option<usize>,
    strict: bool,
) -> Result<String, String> {
    let raw_value = rec.format_value(sample, key);
    if key == "PL" && raw_value.is_none_or(|v| v == ".") {
        if let Some(gl) = rec.format_value(sample, "GL") {
            let values: Vec<_> = gl.split(',').collect();
            if values.iter().all(|v| *v == ".") {
                return missing(key, strict);
            }
            let likelihoods: Vec<f64> = values
                .iter()
                .map(|v| v.parse::<f64>())
                .collect::<Result<_, _>>()
                .map_err(|_| "invalid or partly missing GL")?;
            if likelihoods.iter().any(|v| !v.is_finite()) {
                return Err("non-finite genotype log likelihoods are unsupported".into());
            }
            let best = likelihoods
                .iter()
                .copied()
                .fold(f64::NEG_INFINITY, f64::max);
            let pls = likelihoods
                .iter()
                .map(|v| ((-10.0 * (v - best)).min(i32::MAX as f64).round() as i32).to_string())
                .collect::<Vec<_>>()
                .join(",");
            return Ok(split_value(&pls, alt, rec.alts.len()));
        }
    }
    let Some(raw) = raw_value else {
        return missing(key, strict);
    };
    if key == "GT" {
        let alleles = rec.genotype(sample)?;
        let bases: Vec<_> = alleles
            .into_iter()
            .map(|i| match i {
                None => ".",
                Some(0) => rec.reference.as_str(),
                Some(i) if symbolic(&rec.alts[i - 1]) => "",
                Some(i) => rec.alts[i - 1].as_str(),
            })
            .collect();
        return Ok(bases.join(if raw.contains('|') { "|" } else { "/" }));
    }
    if raw == "." || (key == "FT" && raw == "PASS") {
        return missing(key, strict);
    }
    match key {
        "DP" => {
            let v = raw.parse::<i32>().map_err(|_| "invalid DP")?;
            if v == -1 {
                missing(key, strict)
            } else {
                Ok(v.to_string())
            }
        }
        "GQ" => {
            let v = raw.parse::<f64>().map_err(|_| "invalid GQ")?;
            if v < 0.0 {
                missing(key, strict)
            } else {
                Ok((v + 0.5).floor().to_string())
            }
        }
        "AD" | "PL" => {
            let v = raw
                .split(',')
                .map(|v| v.parse::<i32>().map(|i| i.to_string()))
                .collect::<Result<Vec<_>, _>>();
            match v {
                Ok(v) => Ok(split_value(&v.join(","), alt, rec.alts.len())),
                Err(_) => missing(key, strict),
            }
        }
        // HTSJDK maps GL to normalized PL internally and never returns it as GL.
        "GL" => missing(key, strict),
        "FT" => {
            let mut f: Vec<_> = raw.split(';').collect();
            f.sort_unstable();
            Ok(f.join(";"))
        }
        _ => Ok(raw.to_string()),
    }
}

fn project<R: BufRead, W: Write>(
    reader: R,
    h: &Header,
    mut opts: Options,
    mut writer: W,
) -> Result<(), String> {
    if opts.site.is_empty() && opts.genotype.is_empty() {
        opts.site.extend(
            SITE_COLUMNS[..7]
                .iter()
                .map(|k| k.trim_start_matches('#').into()),
        );
        opts.site.extend(h.info.iter().map(|(s, _)| s.clone()));
        if h.format.iter().any(|k| k == "GT") {
            opts.genotype.push("GT".into());
        }
        opts.genotype
            .extend(h.format.iter().filter(|k| k.as_str() != "GT").cloned());
    }
    if h.samples.is_empty() && opts.site.is_empty() {
        return Err("no samples or site fields".into());
    }
    let mut samples = (0..h.samples.len()).collect::<Vec<_>>();
    samples.sort_by_key(|i| &h.samples[*i]);
    let mut columns = opts.site.clone();
    for &i in &samples {
        for k in &opts.genotype {
            columns.push(format!("{}.{}", h.samples[i].replace(' ', "_"), k));
        }
    }
    let write_err = |e: io::Error| e.to_string();
    writeln!(
        writer,
        "{}",
        if opts.molten {
            "RecordID\tSample\tVariable\tValue".into()
        } else {
            columns.join("\t")
        }
    )
    .map_err(write_err)?;
    let mut record_id = 0u64;
    for line in reader.lines() {
        let line = line.map_err(write_err)?;
        let r = Record::parse(&line, h)?;
        if !h.overlaps(&r) || (!opts.raw && !matches!(r.columns[6], "PASS" | ".")) {
            continue;
        }
        record_id += 1;
        for i in 0..if opts.split { r.alts.len() } else { 1 } {
            let alt = opts.split.then_some(i);
            let mut fields = Vec::with_capacity(columns.len());
            for k in &opts.site {
                let v = site_value(&r, h, k, alt, opts.strict)?;
                if opts.molten {
                    writeln!(writer, "{record_id}\tsite\t{k}\t{v}").map_err(write_err)?;
                } else {
                    fields.push(v);
                }
            }
            for &s in &samples {
                for k in &opts.genotype {
                    let v = genotype_value(&r, s, k, alt, opts.strict)?;
                    if opts.molten {
                        writeln!(
                            writer,
                            "{record_id}\t{}\t{k}\t{v}",
                            h.samples[s].replace(' ', "_")
                        )
                        .map_err(write_err)?;
                    } else {
                        fields.push(v);
                    }
                }
            }
            if !opts.molten {
                writeln!(writer, "{}", fields.join("\t")).map_err(write_err)?;
            }
        }
    }
    writer.flush().map_err(write_err)
}

pub fn run(args: &[String]) -> Result<(), String> {
    let opts = Options::parse(args, true)?;
    let (reader, header) = open_input(&opts)?;
    let path = opts.output.clone().unwrap();
    let input = opts.input.as_deref().unwrap();
    let sources = [
        PathBuf::from(input),
        format!("{input}.idx").into(),
        format!("{input}.tbi").into(),
    ];
    write_outputs(&[Path::new(&path)], &sources, |out| {
        project(reader, &header, opts, &mut out[0])
    })
}
