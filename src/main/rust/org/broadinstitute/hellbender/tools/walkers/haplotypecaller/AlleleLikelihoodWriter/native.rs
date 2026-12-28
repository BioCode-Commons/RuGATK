//! HaplotypeCaller likelihood diagnostics, before allele filtering and
//! realignment. Evidence indices are relative to each sample's read list.
#![allow(non_snake_case)]
use crate::{
    allele_likelihoods_native::SampleEvidenceLikelihoods,
    annotation_utils_native::formatThreeDecimals,
    command_line_program_native::infoEnabled,
    failure::{Failure, HtsResult},
    haplotype_native::Haplotype,
    queryname_sam::exception,
    sam_file_destination_native::getPath,
    simple_interval::SimpleInterval,
    variant_walker_base_native::internal,
};
use ruhtsjdk::htsjdk::samtools::SAMRecord;
use rupicard_barclay::argparser::command_line_argument_parser::ParsedArguments;
use rupicard_jdk::java::{io::file::absolute, lang::double};
use std::{
    borrow::Cow,
    collections::HashMap,
    fs::File,
    io::{self, BufWriter, Write},
    path::Path,
};

/// AssemblyBasedCallerUtils.createAlleleLikelihoodWriter evaluates getPath
/// before the interval constructor. An interval alone has no effect.
pub(crate) fn createAlleleLikelihoodWriter(
    args: &ParsedArguments<'_>,
) -> HtsResult<Option<AlleleLikelihoodWriter>> {
    let Some(raw) = args.get("alm-path").filter(|s| *s != "null") else {
        return Ok(None);
    };
    let path = getPath(raw)?;
    let spec = args.get("alm-interval").filter(|s| *s != "null");
    let interval = SimpleInterval::parse(spec).map_err(|e| match e.class {
        "org.broadinstitute.hellbender.exceptions.UserException" => Failure(2, e.message),
        class => exception(class, e.message),
    })?;
    AlleleLikelihoodWriter::new(&path, Some(interval)).map(Some)
}

pub struct AlleleLikelihoodWriter {
    outputInterval: Option<SimpleInterval>,
    output: Option<BufWriter<File>>,
}

struct Matrix<'a> {
    names: Vec<&'a str>,
    rows: &'a [Vec<f64>],
}

fn matrices<'a>(
    samples: &[&str],
    haplotypes: &[Haplotype],
    likelihoods: &'a [SampleEvidenceLikelihoods],
    reads: &'a [Vec<Cow<'_, SAMRecord>>],
) -> HtsResult<Vec<Matrix<'a>>> {
    if samples.len() != likelihoods.len() || samples.len() != reads.len() {
        return Err(internal("Read and likelihood sample counts differ"));
    }
    likelihoods.iter().zip(reads).map(|(sample, records)| {
        let ids = sample.evidence();
        let rows = sample.rows();
        if rows.len() != haplotypes.len() || rows.iter().any(|row| row.len() < ids.len()) {
            return Err(internal("Invalid sample likelihood dimensions"));
        }
        let mut names = Vec::with_capacity(ids.len());
        for &id in ids {
            let read = records.get(id)
                .ok_or_else(|| internal("Missing read for sample likelihood"))?;
            names.push(read.getReadName().unwrap_or("null"));
        }
        Ok(Matrix { names, rows })
    }).collect()
}

impl AlleleLikelihoodWriter {
    pub fn new(outputPath: &Path, outputInterval: Option<SimpleInterval>) -> HtsResult<Self> {
        // The Java implementation uses FileWriter(outputPath.toString()).
        // A compressed-looking suffix does not change the text encoding.
        let name = outputPath.to_string_lossy();
        let path = Path::new(&*name);
        let file = File::create(path).map_err(|_| {
            let path = absolute(path).unwrap_or_else(|_| name.to_string());
            Failure(2, format!(
                "Couldn't write file {path} because Unable to open %s for writing"
            ))
        })?;
        if outputInterval.is_none() && infoEnabled() {
            eprintln!("INFO AlleleLikelihoodWriter - outputInterval is null! - may cause output file to be excessively large");
        }
        Ok(Self { outputInterval, output: Some(BufWriter::new(file)) })
    }

    fn write(&mut self, body: impl FnOnce(&mut BufWriter<File>) -> io::Result<()>) -> HtsResult<()> {
        let failure = || exception("java.lang.RuntimeException", "Unable to write matrix to file");
        let output = self.output.as_mut().ok_or_else(failure)?;
        if body(output).and_then(|_| output.flush()).is_err() {
            // Avoid a second write attempt from BufWriter::drop.
            if let Some(output) = self.output.take() {
                let _ = output.into_parts();
            }
            return Err(failure());
        }
        Ok(())
    }

    pub fn writeAlleleLikelihoods(
        &mut self,
        samples: &[&str],
        haplotypes: &[Haplotype],
        likelihoods: &[SampleEvidenceLikelihoods],
        reads: &[Vec<Cow<'_, SAMRecord>>],
    ) -> HtsResult<()> {
        let first = haplotypes.first().ok_or_else(|| exception(
            "java.lang.IndexOutOfBoundsException", "Index 0 out of bounds for length 0",
        ))?;
        let loc = first.getGenomeLocation().ok_or_else(|| exception(
            "java.lang.NullPointerException", "missing haplotype location",
        ))?;
        if self.outputInterval.as_ref().is_some_and(|interval| !interval.contains(Some(loc))) {
            return Ok(());
        }
        let matrices = matrices(samples, haplotypes, likelihoods, reads)?;
        let bases: Vec<_> = haplotypes.iter().map(Haplotype::getDisplayString).collect();
        self.write(|out| {
            writeln!(out, "> Location {}:{}-{}", loc.getContig(), loc.getStart(), loc.getEnd())?;
            writeln!(out, ">> Haplotypes")?;
            for (i, haplotype) in bases.iter().enumerate() {
                writeln!(out, "{i:04}\t{haplotype}")?;
            }
            // Each value appears twice. Retain just the compact text of
            // one sample, including the space after its last column.
            let mut matrix = String::new();
            for (sample, data) in samples.iter().zip(&matrices) {
                writeln!(out, ">> Sample {sample}")?;
                writeln!(out, ">>> Reads")?;
                for (read, name) in data.names.iter().enumerate() {
                    writeln!(out, "{read:04}\t{name}")?;
                }
                writeln!(out, ">>> Matrix")?;
                matrix.clear();
                for row in data.rows {
                    for &value in &row[..data.names.len()] {
                        matrix.push_str(&double::toString(value));
                        matrix.push(' ');
                    }
                    matrix.push('\n');
                }
                out.write_all(matrix.as_bytes())?;
                writeln!(out, ">>> Read->Haplotype in Full")?;
                for (allele, row) in matrix.split_terminator('\n').enumerate() {
                    for (read, value) in row.split_ascii_whitespace().enumerate() {
                        writeln!(out, "{read:04}\t{}\t{value}\t{allele:04}\t{}",
                            data.names[read], bases[allele])?;
                    }
                    writeln!(out)?;
                }
            }
            Ok(())
        })
    }

    /// The alternate read-major format is used by
    /// FlowPairHMMAlignReadsToHaplotypes. It has no interval filter.
    #[allow(clippy::too_many_arguments)]
    pub fn writeAlleleLikelihoodsAsMatrix(
        &mut self,
        samples: &[&str],
        haplotypes: &[Haplotype],
        likelihoods: &[SampleEvidenceLikelihoods],
        reads: &[Vec<Cow<'_, SAMRecord>>],
        haplotypeToNameMap: &HashMap<String, String>,
        writeHeader: bool,
        _readCount: i32,
    ) -> HtsResult<()> {
        let matrices = matrices(samples, haplotypes, likelihoods, reads)?;
        let header = writeHeader.then(|| {
            let mut text = String::from("Read");
            for haplotype in haplotypes {
                let bases = haplotype.getDisplayString();
                text.push('\t');
                text.push_str(haplotypeToNameMap.get(&*bases).map_or("null", String::as_str));
            }
            text.push('\n');
            text
        });
        self.write(|out| {
            for data in &matrices {
                if let Some(text) = &header {
                    out.write_all(text.as_bytes())?;
                }
                for (read, name) in data.names.iter().enumerate() {
                    out.write_all(name.as_bytes())?;
                    for row in data.rows {
                        write!(out, "\t{}", formatThreeDecimals(row[read]))?;
                    }
                    writeln!(out)?;
                }
            }
            Ok(())
        })
    }

    pub fn close(&mut self) -> HtsResult<()> {
        let failure = || exception("java.lang.RuntimeException", "Unable to close matrix file");
        let mut output = self.output.take().ok_or_else(failure)?;
        let result = output.flush();
        let _ = output.into_parts();
        result.map_err(|_| failure())
    }
}
