//! Simple indel, SNP, SNP mask and sample-IUPAC rules of FastaAlternateReferenceMaker.
use crate::{
    fasta_reference_maker::{generate, Args},
    variant_walker::{open_vcf, read_header, symbolic, Interval, Record},
};
use std::{
    collections::{BTreeMap, BTreeSet},
    io::BufRead,
    path::Path,
};

enum Change {
    Deletion(usize),
    Replace(Vec<u8>),
}

fn iupac(a: u8, b: u8) -> u8 {
    match (a.min(b), a.max(b)) {
        (b'A', b'C') => b'M',
        (b'A', b'G') => b'R',
        (b'A', b'T') => b'W',
        (b'C', b'G') => b'S',
        (b'C', b'T') => b'Y',
        (b'G', b'T') => b'K',
        (x, y) if x == y && b"ACGT".contains(&x) => x,
        _ => b'N',
    }
}

fn sample_base(record: &Record<'_>, sample: usize) -> Result<Vec<u8>, String> {
    let gt = record.genotype(sample)?;
    let alleles: Vec<&str> = gt
        .into_iter()
        .map(|i| match i {
            None => ".",
            Some(0) => record.reference.as_str(),
            Some(i) => record.alts[i - 1].as_str(),
        })
        .collect();
    let first = *alleles.first().ok_or("missing GT for IUPAC sample")?;
    if alleles.contains(&"*") {
        if alleles.iter().all(|a| *a == "*") {
            return Err("spanning-deletion genotype cannot be written as a FASTA base".into());
        }
        let concrete = if first == "*" {
            *alleles
                .get(1)
                .ok_or("missing second spanning-deletion allele")?
        } else {
            first
        };
        return Ok(concrete.as_bytes().into());
    }
    if alleles.contains(&".") || !alleles.iter().any(|a| *a != first) {
        return Ok(first.as_bytes().into());
    }
    let second = alleles[1];
    Ok(vec![iupac(first.as_bytes()[0], second.as_bytes()[0])])
}

fn change(record: &Record<'_>, sample: Option<usize>) -> Result<Option<Change>, String> {
    if !matches!(record.columns[6], "PASS" | ".") {
        return Ok(None);
    }
    let kind = record.variant_type();
    if kind == "SNP" {
        let bases = if let Some(sample) = sample {
            sample_base(record, sample)?
        } else {
            record
                .alts
                .iter()
                .find(|a| a.as_str() != "*" && !symbolic(a))
                .ok_or("missing concrete ALT allele")?
                .as_bytes()
                .to_vec()
        };
        return Ok(Some(Change::Replace(bases)));
    }
    if kind == "INDEL" && record.alts.len() == 1 {
        let alt = record.alts[0].as_bytes();
        let reference = record.reference.as_bytes();
        if alt[0] == reference[0] {
            if alt.len() == 1 {
                return Ok(Some(Change::Deletion(reference.len() - 1)));
            }
            if reference.len() == 1 {
                return Ok(Some(Change::Replace(alt.to_vec())));
            }
        }
    }
    Ok(None)
}

fn visit_calls<F>(
    path: &str,
    sample: Option<&str>,
    intervals: &[Interval],
    mut visit: F,
) -> Result<(), String>
where
    F: FnMut(&Record<'_>, Option<usize>) -> Result<(), String>,
{
    if ![".tbi", ".idx"]
        .iter()
        .any(|suffix| Path::new(&format!("{path}{suffix}")).is_file())
    {
        return Err(format!("indexed VCF is required for {path}"));
    }
    let mut reader = open_vcf(path)?;
    let header = read_header(&mut *reader)?;
    let sample = sample
        .map(|name| {
            header
                .samples
                .iter()
                .position(|s| s == name)
                .ok_or_else(|| format!("IUPAC sample {name} is not in {path}"))
        })
        .transpose()?;
    for line in reader.lines() {
        let line = line.map_err(|e| e.to_string())?;
        let record = Record::parse(&line, &header)?;
        if intervals
            .iter()
            .any(|i| i.contig == record.columns[0] && i.start <= record.pos && record.pos <= i.end)
        {
            visit(&record, sample)?;
        }
    }
    Ok(())
}

pub fn run(args: &[String]) -> Result<(), String> {
    let opts = Args::parse(args, true)?;
    generate(&opts, |intervals| {
        let mut changes: BTreeMap<String, BTreeMap<i32, Change>> = BTreeMap::new();
        visit_calls(
            opts.variants.as_deref().unwrap(),
            opts.sample.as_deref(),
            intervals,
            |rec, sample| {
                let sites = changes.entry(rec.columns[0].into()).or_default();
                if let std::collections::btree_map::Entry::Vacant(entry) = sites.entry(rec.pos) {
                    if let Some(action) = change(rec, sample)? {
                        entry.insert(action);
                    }
                }
                Ok(())
            },
        )?;
        let mut masks: BTreeMap<String, BTreeSet<i32>> = BTreeMap::new();
        if let Some(mask) = opts.mask.as_deref() {
            visit_calls(mask, None, intervals, |rec, _| {
                if rec.variant_type() == "SNP" {
                    masks
                        .entry(rec.columns[0].into())
                        .or_default()
                        .insert(rec.pos);
                }
                Ok(())
            })?;
        }
        let mut deletion_remaining = 0;
        let priority = opts.mask_priority;
        Ok(move |iv: &Interval, bases: Vec<u8>| {
            let mut result = Vec::with_capacity(bases.len());
            let calls = changes.get(&iv.contig);
            let mask = masks.get(&iv.contig);
            for (pos, base) in (iv.start..=iv.end).zip(bases) {
                if deletion_remaining > 0 {
                    deletion_remaining -= 1;
                    continue;
                }
                let masked = mask.is_some_and(|set| set.contains(&pos));
                if masked && priority {
                    result.push(b'N');
                    continue;
                }
                match calls.and_then(|c| c.get(&pos)) {
                    Some(Change::Deletion(n)) => {
                        deletion_remaining = *n;
                        result.push(base);
                    }
                    Some(Change::Replace(alleles)) => result.extend(alleles),
                    None if masked => result.push(b'N'),
                    None => result.push(base),
                }
            }
            Ok(result)
        })
    })
}
