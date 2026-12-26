//! Native implementation of the variant worker's existing records protocol.
#![allow(non_snake_case)]

use ruhtsjdk::htsjdk::variant::{
    variantcontext::{Genotype, VariantAttribute as Value, VariantContext},
    vcf::{VCFFileReader, VCFHeader, VCFReader},
};
use rupicard_jdk::java::lang::double;
use std::{
    ffi::OsString,
    fmt::Write as _,
    io::{self, BufWriter, Write},
};

fn list<T>(out: &mut String, values: &[T], append: impl Fn(&mut String, &T)) {
    for (i, item) in values.iter().enumerate() {
        if i != 0 {
            out.push(',');
        }
        append(out, item);
    }
}

fn ints(out: &mut String, values: &[i32]) {
    list(out, values, |out, x| write!(out, "{x}").unwrap());
}

fn value(out: &mut String, attr: &Value) {
    match attr {
        Value::List(items) => list(out, items, value),
        Value::Integers(items) => ints(out, items),
        Value::Doubles(items) => list(out, items, |out, x| out.push_str(&double::toString(*x))),
        Value::Alleles(items) => list(out, items, |out, x| write!(out, "{x}").unwrap()),
        Value::Float(x) => out.push_str(&double::floatToString(*x)),
        Value::Double(x) => out.push_str(&double::toString(*x)),
        Value::String(s) => out.push_str(s),
        other => write!(out, "{other}").unwrap(),
    }
}

fn genotypeValue(out: &mut String, v: &VariantContext, g: Option<&Genotype>, name: &str) {
    let Some(g) = g else {
        out.push(if name == "GT" { '~' } else { '.' });
        return;
    };
    match name {
        "GT" if !g.isAvailable() => out.push('~'),
        "GT" => {
            let separator = if g.isPhased() { '|' } else { '/' };
            for (index, a) in g.getAlleles().iter().enumerate() {
                if index != 0 {
                    out.push(separator);
                }
                if a.isNoCall() {
                    out.push('.');
                } else {
                    write!(out, "{}", v.getAlleleIndex(a)).unwrap();
                }
            }
        }
        "AD" => match g.getAD() {
            Some(x) => ints(out, x),
            None => out.push('.'),
        },
        "PL" => match g.getPL() {
            Some(x) => ints(out, x),
            None => out.push('.'),
        },
        "DP" => {
            if g.hasDP() {
                write!(out, "{}", g.getDP()).unwrap()
            } else {
                out.push('.')
            }
        }
        // The internal transport retains GQ values above 99.
        "GQ" => {
            if g.hasGQ() {
                write!(out, "{}", g.getGQ()).unwrap()
            } else {
                out.push('.')
            }
        }
        "FT" => out.push_str(g.getFilters().unwrap_or(".")),
        _ => g.withExtendedAttribute(name, |attr| match attr {
            None | Some(Value::Null) => out.push('.'),
            Some(x) => value(out, x),
        }),
    }
}

fn record(row: &mut String, variant: &VariantContext, header: &VCFHeader) -> Result<(), String> {
    row.clear();
    write!(
        row,
        "{}\t{}\t{}\t{}\t",
        variant.getContig(),
        variant.getStart(),
        variant.getID(),
        variant.getReference().getDisplayString()
    )
    .unwrap();
    let alt = variant.getAlternateAlleles();
    if alt.is_empty() {
        row.push('.');
    } else {
        list(row, alt, |r, a| r.push_str(&a.getDisplayString()));
    }
    write!(
        row,
        "\t{}\t",
        double::toString(variant.getPhredScaledQual())
    )
    .unwrap();
    if !variant.filtersWereApplied() {
        row.push('.');
    } else if !variant.isFiltered() {
        row.push_str("PASS");
    } else {
        for (i, filter) in variant.filtersInIterationOrder().iter().enumerate() {
            if i != 0 {
                row.push(';');
            }
            row.push_str(filter);
        }
    }
    row.push('\t');
    let keys = variant.attributeKeysInIterationOrder();
    if keys.is_empty() {
        row.push('.');
    }
    for (i, key) in keys.iter().enumerate() {
        if i != 0 {
            row.push(';');
        }
        row.push_str(key);
        let attr = variant
            .getAttribute(key)
            .ok_or_else(|| format!("Missing INFO key {key}"))?;
        if !matches!(attr, Value::Boolean(true)) {
            row.push('=');
            value(row, attr);
        }
    }
    if header.hasGenotypingData() {
        let mut names = variant
            .calcVCFGenotypeKeys(header)
            .map_err(|e| e.to_string())?;
        if names.is_empty() {
            names.push("GT".into());
        }
        for (i, key) in names.iter().enumerate() {
            row.push(if i == 0 { '\t' } else { ':' });
            row.push_str(key);
        }
        for sample in header.getGenotypeSamples() {
            let g = variant
                .getGenotype(sample.as_str())
                .map_err(|e| e.to_string())?;
            for (i, key) in names.iter().enumerate() {
                row.push(if i == 0 { '\t' } else { ':' });
                genotypeValue(row, variant, g.map(|x| x.as_ref()), key);
            }
        }
    }
    Ok(())
}

fn read(reader: &mut VCFFileReader, out: &mut impl Write) -> Result<(), String> {
    let header = reader.getFileHeader().clone();
    if let Some(version) = header.getVCFHeaderVersion() {
        if !matches!(version.name(), "VCF4_0" | "VCF4_1" | "VCF4_2") {
            return Err(format!(
                "java.lang.IllegalArgumentException: unsupported VCF transport version: {}",
                version.getVersionString()
            ));
        }
    }
    let mut row = String::from("RuGATK-HTSJDK-variant-1\n##fileformat=VCFv4.2\n");
    for line in header.getMetaDataInInputOrder() {
        if matches!(line.getKey(), "INFO" | "FORMAT" | "contig") {
            writeln!(
                &mut row,
                "##{}",
                line.toString().map_err(|e| e.to_string())?
            )
            .unwrap();
        }
    }
    row.push_str("#CHROM\tPOS\tID\tREF\tALT\tQUAL\tFILTER\tINFO");
    if header.hasGenotypingData() {
        row.push_str("\tFORMAT");
        for sample in header.getGenotypeSamples() {
            row.push('\t');
            row.push_str(sample);
        }
    }
    writeln!(out, "{row}").map_err(|e| e.to_string())?;
    let mut it = reader.iterator().map_err(|e| e.to_string())?;
    for variant in &mut it {
        record(&mut row, &variant.map_err(|e| e.to_string())?, &header)?;
        writeln!(out, "{row}").map_err(|e| e.to_string())?;
    }
    Ok(())
}

pub(super) fn run(args: Vec<OsString>) -> Result<(), String> {
    let [input, require_index] = args.as_slice() else {
        return Err("expected VCF path and require-index flag".into());
    };
    let indexed = require_index.eq_ignore_ascii_case("true");
    let mut reader = VCFFileReader::withRequirement(input, indexed).map_err(|e| e.to_string())?;
    let mut out = BufWriter::new(io::stdout().lock());
    let result = read(&mut reader, &mut out);
    let flushed = out.flush().map_err(|e| e.to_string());
    let closed = reader.close().map_err(|e| e.to_string());
    result.and(flushed).and(closed)
}
