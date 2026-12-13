//! Simple indel, SNP, SNP mask and sample-IUPAC rules of FastaAlternateReferenceMaker.
use crate::{
    base_utils::basesToIUPAC,
    fasta_reference_maker::{generate, Args, Dictionary, FastaError, Traversal},
    simple_interval::SimpleInterval,
    variant_walker::{open_vcf, symbolic, Record},
};
use std::{collections::BTreeMap, io::BufRead, path::Path, process::ExitCode};

enum Change {
    Deletion(usize),
    Replace(Vec<u8>),
    Invalid(String),
}

/// GATK FastaAlternateReferenceMaker.getIUPACBase(Genotype).
#[allow(non_snake_case)]
fn getIUPACBase(record: &Record<'_>, sample: usize) -> Result<Vec<u8>, String> {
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
    Ok(vec![basesToIUPAC(
        first.as_bytes()[0],
        second.as_bytes()[0],
    )])
}

/// FastaAlternateReferenceMaker.getFirstConcreteAltAllele(List<Allele>).
#[allow(non_snake_case)]
fn getFirstConcreteAltAllele(alt_alleles: &[String]) -> Option<&str> {
    alt_alleles
        .iter()
        .map(String::as_str)
        .find(|&a| a != "*" && a != "." && !symbolic(a))
}

/// Prepare the variant-specific branches of FastaAlternateReferenceMaker.handlePosition.
fn change(record: &Record<'_>, sample: Option<usize>) -> Result<Option<Change>, String> {
    if !matches!(record.columns[6], "PASS" | ".") {
        return Ok(None);
    }
    let kind = record.variant_type();
    if kind == "SNP" {
        let alternate =
            getFirstConcreteAltAllele(&record.alts).ok_or("missing concrete ALT allele")?;
        let bases = if let Some(sample) = sample {
            getIUPACBase(record, sample)?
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
    intervals: &[SimpleInterval],
    index: &Dictionary,
    mut visit: F,
) -> Result<bool, FastaError>
where
    F: FnMut(&Record<'_>, Option<usize>) -> Result<(), String>,
{
    let indexed = [".tbi", ".idx"]
        .iter()
        .any(|suffix| Path::new(&format!("{path}{suffix}")).is_file());
    let lower = path.to_ascii_lowercase();
    if !indexed
        && Path::new(path).is_file()
        && [".gz", ".gzip", ".bgz", ".bgzf"]
            .iter()
            .any(|s| lower.ends_with(s))
    {
        return Err(FastaError::User(format!("An index is required but was not found for file {path}. Support for unindexed block-compressed files has been temporarily disabled. Try running IndexFeatureFile on the input.")));
    }
    let (reader, header) = open_vcf(path, indexed)?;
    if !header.lengths.is_empty() {
        let mut shared = false;
        for (contig, ref_length) in index {
            if let Some(&length) = header.lengths.get(contig) {
                if length > 0 && length != *ref_length {
                    return Err(
                        format!("VCF and reference disagree on the length of {contig}").into(),
                    );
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
    if !indexed {
        return Ok(false);
    }
    for line in reader.lines() {
        let line = line.map_err(|e| e.to_string())?;
        let record = Record::parse(&line, &header)?;
        if intervals.iter().any(|i| {
            i.getContig() == record.columns[0]
                && i.getStart() <= record.end
                && record.pos <= i.getEnd()
        }) {
            visit(&record, sample)?;
        }
    }
    Ok(true)
}

enum SiteError<'a> {
    MissingIndex(&'a str),
    Invalid(&'a str),
}

struct AlternateSites<'a> {
    calls: BTreeMap<String, BTreeMap<i32, Change>>,
    masks: BTreeMap<String, BTreeMap<i32, i32>>,
    missing_calls: Option<&'a str>,
    missing_mask: Option<&'a str>,
    mask_priority: bool,
}

impl AlternateSites<'_> {
    /// FastaAlternateReferenceMaker.isMasked(FeatureContext).
    #[allow(non_snake_case)]
    fn isMasked(&self, contig: &str, pos: i32) -> Result<bool, SiteError<'_>> {
        if let Some(path) = self.missing_mask {
            return Err(SiteError::MissingIndex(path));
        }
        Ok(self
            .masks
            .get(contig)
            .and_then(|sites| sites.range(..=pos).next_back())
            .is_some_and(|(_, end)| pos <= *end))
    }

    /// FastaAlternateReferenceMaker.handlePosition(SimpleInterval, byte, FeatureContext).
    #[allow(non_snake_case)]
    fn handlePosition<'a>(
        &'a self,
        contig: &str,
        pos: i32,
        deletion: &mut usize,
    ) -> Result<Option<&'a [u8]>, SiteError<'a>> {
        if *deletion > 0 {
            *deletion -= 1;
            return Ok(Some(b""));
        }
        if self.mask_priority && self.isMasked(contig, pos)? {
            return Ok(Some(b"N"));
        }
        if let Some(path) = self.missing_calls {
            return Err(SiteError::MissingIndex(path));
        }
        match self.calls.get(contig).and_then(|sites| sites.get(&pos)) {
            Some(Change::Deletion(n)) => {
                *deletion = *n;
                Ok(None)
            }
            Some(Change::Replace(bases)) => Ok(Some(bases)),
            Some(Change::Invalid(error)) => Err(SiteError::Invalid(error)),
            None if !self.mask_priority && self.isMasked(contig, pos)? => Ok(Some(b"N")),
            None => Ok(None),
        }
    }

    fn stopping_point(
        &self,
        intervals: &[SimpleInterval],
    ) -> Result<Option<(usize, String)>, String> {
        if self.missing_calls.is_none() && self.missing_mask.is_none() {
            return Ok(None);
        }
        let mut deletion = 0;
        for (i, iv) in intervals.iter().enumerate() {
            for pos in iv.getStart()..=iv.getEnd() {
                match self.handlePosition(iv.getContig(), pos, &mut deletion) {
                    Ok(_) => {}
                    Err(SiteError::MissingIndex(path)) => {
                        // A new disjoint sequence flushes its predecessor only after its first base succeeds.
                        let completed = if pos == iv.getStart() {
                            i.saturating_sub(1)
                        } else {
                            i
                        };
                        return Ok(Some((completed, missing_index(path))));
                    }
                    Err(SiteError::Invalid(error)) => {
                        return Err(format!("{}:{pos}: {error}", iv.getContig()))
                    }
                }
            }
        }
        Ok(None)
    }
}

fn missing_index(path: &str) -> String {
    format!("Input {path} must support random access to enable queries by interval. If it's a file, please index it using the bundled tool IndexFeatureFile")
}

fn generate_alternate(args: &[String]) -> Result<(), FastaError> {
    let opts = Args::parse(args, true)?;
    generate(&opts, |intervals, index| {
        let mut changes: BTreeMap<String, BTreeMap<i32, Change>> = BTreeMap::new();
        let variant = opts.variants.as_deref().unwrap();
        let variant_indexed = visit_calls(
            variant,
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
        let mut missing_mask = None;
        if let Some(mask) = opts.mask.as_deref() {
            let indexed = visit_calls(mask, None, intervals, index, |rec, _| {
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
            if !indexed {
                missing_mask = Some(mask);
            }
        }
        // Prefix maxima allow SNP annotations with INFO/END to mask every overlapping locus.
        for sites in masks.values_mut() {
            let mut farthest = 0;
            for end in sites.values_mut() {
                farthest = farthest.max(*end);
                *end = farthest;
            }
        }
        let sites = AlternateSites {
            calls: changes,
            masks,
            missing_calls: (!variant_indexed).then_some(variant),
            missing_mask,
            mask_priority: opts.mask_priority,
        };
        let stopped = sites.stopping_point(intervals)?;
        let mut deletion = 0;
        Ok(Traversal {
            stopped,
            transform: move |iv: &SimpleInterval, bases: Vec<u8>| {
                let mut result = Vec::with_capacity(bases.len());
                for (pos, base) in (iv.getStart()..=iv.getEnd()).zip(bases) {
                    match sites.handlePosition(iv.getContig(), pos, &mut deletion) {
                        Ok(Some(bases)) => result.extend_from_slice(bases),
                        Ok(None) => result.push(base),
                        Err(SiteError::Invalid(error)) => {
                            return Err(format!("{}:{pos}: {error}", iv.getContig()))
                        }
                        Err(SiteError::MissingIndex(path)) => return Err(missing_index(path)),
                    }
                }
                Ok(result)
            },
        })
    })
}

pub fn run(args: &[String]) -> Result<(), String> {
    generate_alternate(args).map_err(FastaError::into_message)
}

pub fn run_cli(args: &[String]) -> ExitCode {
    match generate_alternate(args) {
        Ok(()) => ExitCode::SUCCESS,
        Err(FastaError::User(message)) => {
            eprintln!("A USER ERROR has occurred: {message}");
            ExitCode::from(2)
        }
        Err(FastaError::Other(message)) => {
            eprintln!("{message}");
            ExitCode::FAILURE
        }
    }
}
