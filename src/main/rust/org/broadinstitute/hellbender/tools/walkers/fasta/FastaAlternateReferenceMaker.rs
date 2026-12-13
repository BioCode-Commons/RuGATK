//! Simple indel, SNP, SNP mask and sample-IUPAC rules of FastaAlternateReferenceMaker.
use crate::{
    fasta_reference_maker::{generate, Args, Dictionary},
    variant_walker::{open_vcf, symbolic, Interval, Record},
};
use std::{collections::BTreeMap, io::BufRead, path::Path};

enum Change {
    Deletion(usize),
    Replace(Vec<u8>),
    Invalid(String),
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
    // GATK returns the first allele for mixed and non-heterozygous genotypes.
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
        let alternate = record
            .alts
            .iter()
            .find(|a| a.as_str() != "*" && !symbolic(a))
            .ok_or("missing concrete ALT allele")?;
        let bases = if let Some(sample) = sample {
            sample_base(record, sample)?
        } else {
            alternate.as_bytes().to_vec()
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
    index: &Dictionary,
    mut visit: F,
) -> Result<(), String>
where
    F: FnMut(&Record<'_>, Option<usize>) -> Result<(), String>,
{
    if ![".tbi", ".idx"]
        .iter()
        .any(|suffix| Path::new(&format!("{path}{suffix}")).is_file())
    {
        return Err(format!(
            "Input {path} must support random access to enable queries by interval. Run IndexFeatureFile on this VCF."
        ));
    }
    let (reader, header) = open_vcf(path, true)?;
    if !header.lengths.is_empty() {
        let mut shared = false;
        for (contig, ref_length) in index {
            if let Some(&length) = header.lengths.get(contig) {
                if length > 0 && length != *ref_length {
                    return Err(format!(
                        "VCF and reference disagree on the length of {contig}"
                    ));
                }
                shared = true;
            }
        }
        if !shared {
            return Err("VCF and reference dictionaries share no contigs".into());
        }
    }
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
            .any(|i| i.contig == record.columns[0] && i.start <= record.end && record.pos <= i.end)
        {
            visit(&record, sample)?;
        }
    }
    Ok(())
}

pub fn run(args: &[String]) -> Result<(), String> {
    let opts = Args::parse(args, true)?;
    generate(&opts, |intervals, index| {
        let mut changes: BTreeMap<String, BTreeMap<i32, Change>> = BTreeMap::new();
        visit_calls(
            opts.variants.as_deref().unwrap(),
            opts.sample.as_deref(),
            intervals,
            index,
            |rec, sample| {
                let sites = changes.entry(rec.columns[0].into()).or_default();
                if let std::collections::btree_map::Entry::Vacant(entry) = sites.entry(rec.pos) {
                    // Apply errors only if traversal reaches this SNP. A deletion or priority mask
                    // can suppress the site before GATK asks for the genotype.
                    match change(rec, sample) {
                        Ok(Some(action)) => {
                            entry.insert(action);
                        }
                        Err(error) => {
                            entry.insert(Change::Invalid(error));
                        }
                        Ok(None) => {}
                    }
                }
                Ok(())
            },
        )?;
        let mut masks: BTreeMap<String, BTreeMap<i32, i32>> = BTreeMap::new();
        if let Some(mask) = opts.mask.as_deref() {
            visit_calls(mask, None, intervals, index, |rec, _| {
                if rec.variant_type() == "SNP" {
                    masks
                        .entry(rec.columns[0].into())
                        .or_default()
                        .entry(rec.pos)
                        .and_modify(|end| *end = (*end).max(rec.end))
                        .or_insert(rec.end);
                }
                Ok(())
            })?;
        }
        // Prefix maxima allow SNP annotations with INFO/END to mask every overlapping locus.
        for sites in masks.values_mut() {
            let mut farthest = 0;
            for end in sites.values_mut() {
                farthest = farthest.max(*end);
                *end = farthest;
            }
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
                let masked = mask
                    .and_then(|sites| sites.range(..=pos).next_back())
                    .is_some_and(|(_, end)| pos <= *end);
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
                    Some(Change::Invalid(error)) => {
                        return Err(format!("{}:{pos}: {error}", iv.contig))
                    }
                    None if masked => result.push(b'N'),
                    None => result.push(base),
                }
            }
            Ok(result)
        })
    })
}
