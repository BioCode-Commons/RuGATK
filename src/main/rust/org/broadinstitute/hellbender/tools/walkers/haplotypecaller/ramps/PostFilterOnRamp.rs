//! Reads and likelihood matrices at a POST_FILTER_ON checkpoint.
#![allow(non_snake_case)]
use crate::{
    failure::{Failure, HtsResult},
    haplotype_native::Haplotype,
    on_ramp_base::{CSVReader, OnRampBase},
    queryname_sam::exception,
    simple_interval::SimpleInterval,
};
use ruhtsjdk::htsjdk::samtools::SAMRecord;
use rupicard_jdk::java::lang::{double, integer, j_str::JStr};
use std::{collections::HashMap, io, path::Path};

const HAPLOTYPE_START_COLUMN: usize = 2;
const IGNORE_DANGLING_READS: bool = true;
type ReadNames<'a> = HashMap<&'a str, [Option<&'a SAMRecord>; 2]>;

fn ioError(e: impl std::fmt::Display) -> Failure {
    exception("java.io.IOException", e)
}
fn number(s: &str) -> Failure {
    exception(
        "java.lang.NumberFormatException",
        format!("For input string: \"{s}\""),
    )
}
fn cell<'a>(row: &[&'a str], column: usize) -> HtsResult<&'a str> {
    row.get(column).copied().ok_or_else(|| {
        exception(
            "java.lang.ArrayIndexOutOfBoundsException",
            format!("Index {column} out of bounds for length {}", row.len()),
        )
    })
}

pub struct SampleMatrix<'a> {
    pub evidence: Vec<&'a SAMRecord>,
    /// One row per haplotype. The checkpoint allocates one trailing
    /// column duplicating the last value, outside the active evidence.
    pub values: Vec<Vec<f64>>,
}
pub struct AlleleLikelihoods<'a> {
    pub alleles: Vec<Haplotype>,
    pub samples: Vec<SampleMatrix<'a>>,
}

pub struct PostFilterOnRamp {
    pub base: OnRampBase,
}
impl PostFilterOnRamp {
    pub fn new(filename: &Path) -> io::Result<Self> {
        Ok(Self {
            base: OnRampBase::new(filename)?,
        })
    }
    pub fn close(self) {
        self.base.close()
    }

    /// Supply each group's values in the source Map's iteration order.
    /// The two name maps are global across samples. Later entries in a
    /// group collection replace earlier ones, then the first map wins.
    pub fn getAlleleLikelihoods<'a>(
        &mut self,
        loc: &SimpleInterval,
        regionLabel: &str,
        name: &str,
        sampleList: &[&str],
        readsBySample: &[&'a [SAMRecord]],
        readsBySample2: &[&'a [SAMRecord]],
        warn: &mut impl FnMut(&str),
    ) -> HtsResult<AlleleLikelihoods<'a>> {
        let mut haplotypes = self
            .base
            .getHaplotypes(loc, &format!("{name}.haplotypes"))
            .map_err(ioError)?;
        let first = Self::collectReadNames(readsBySample);
        let second = Self::collectReadNames(readsBySample2);
        let mut samples = Vec::with_capacity(sampleList.len());
        for sample in sampleList {
            let prefix = format!("{name}.samples.{sample}");
            let evidence = self.enrichReads(loc, &format!("{prefix}.reads"), &first, &second)?;
            let values = self.getSampleMatrix(
                loc,
                regionLabel,
                &format!("{prefix}.matrix"),
                &haplotypes,
                &evidence,
                warn,
            )?;
            samples.push(SampleMatrix { evidence, values });
        }
        // IndexedAlleleList is constructed after reading the full matrices.
        let mut i = 0;
        while i < haplotypes.len() {
            if haplotypes[..i].contains(&haplotypes[i]) {
                haplotypes.remove(i);
            } else {
                i += 1;
            }
        }
        Ok(AlleleLikelihoods {
            alleles: haplotypes,
            samples,
        })
    }

    fn collectReadNames<'a>(readsBySample: &[&'a [SAMRecord]]) -> ReadNames<'a> {
        let mut map = ReadNames::new();
        for &group in readsBySample {
            for read in group {
                let name = read.getReadName().unwrap_or("null");
                map.entry(name).or_default()[usize::from(read.getSupplementaryAlignmentFlag())] =
                    Some(read);
            }
        }
        map
    }

    fn enrichReads<'a>(
        &mut self,
        loc: &SimpleInterval,
        name: &str,
        readsByName: &ReadNames<'a>,
        readsByName2: &ReadNames<'a>,
    ) -> HtsResult<Vec<&'a SAMRecord>> {
        let bytes = self.base.getEntry(Some(loc), name).map_err(ioError)?;
        let mut reader = CSVReader::new(&bytes).map_err(ioError)?;
        let nameColumn = reader.getColumn("name").map_err(ioError)?;
        let suppColumn = reader.getColumn("supp").map_err(ioError)?;
        let mut enriched = Vec::new();
        while let Some(row) = reader.next() {
            let readName = cell(&row, nameColumn)?;
            let value = cell(&row, suppColumn)?;
            let supp =
                usize::from(integer::parseInt(&JStr::from(value)).map_err(|_| number(value))? != 0);
            let first = readsByName.get(readName).and_then(|v| v[supp]);
            if let Some(read) = first.or_else(|| readsByName2.get(readName).and_then(|v| v[supp])) {
                enriched.push(read);
            } else if !IGNORE_DANGLING_READS {
                return Err(ioError(format!("no such read: {readName},{supp}")));
            }
        }
        Ok(enriched)
    }

    fn getSampleMatrix(
        &mut self,
        loc: &SimpleInterval,
        regionLabel: &str,
        name: &str,
        haplotypes: &[Haplotype],
        reads: &[&SAMRecord],
        warn: &mut impl FnMut(&str),
    ) -> HtsResult<Vec<Vec<f64>>> {
        let bytes = self.base.getEntry(Some(loc), name).map_err(ioError)?;
        let mut reader = CSVReader::new(&bytes).map_err(ioError)?;
        if reader.getColumnCount() != haplotypes.len() + HAPLOTYPE_START_COLUMN {
            return Err(ioError(format!(
                "column count {} does not match number of haplotypes {}",
                reader.getColumnCount(),
                haplotypes.len()
            )));
        }
        let mut matrix = vec![vec![0.0; reads.len() + 1]; haplotypes.len()];
        let mut row = 0;
        while let Some(fields) = reader.next() {
            let readName = cell(&fields, 0)?;
            let read = reads.get(row).ok_or_else(|| {
                exception(
                    "java.lang.IndexOutOfBoundsException",
                    format!("Index: {row}, Size: {}", reads.len()),
                )
            })?;
            if read.getReadName() != Some(readName) {
                if IGNORE_DANGLING_READS {
                    warn(&format!(
                        "ignoring dangling read {readName} on {regionLabel}"
                    ));
                    continue;
                }
                return Err(ioError(format!(
                    "Matrix read {readName} does not match expected {}",
                    read.getReadName().unwrap_or("null")
                )));
            }
            for (i, values) in matrix.iter_mut().enumerate() {
                let value = cell(&fields, i + HAPLOTYPE_START_COLUMN)?;
                values[row] = double::parseDouble(&JStr::from(value)).map_err(|_| number(value))?;
            }
            row += 1;
        }
        if row != reads.len() {
            return Err(ioError(format!(
                "{row} rows found, but there are {} reads",
                reads.len()
            )));
        }
        for values in &mut matrix {
            // Preserve the source's read of row - 1 for empty samples.
            if row == 0 {
                return Err(exception(
                    "java.lang.ArrayIndexOutOfBoundsException",
                    "Index -1 out of bounds for length 1",
                ));
            }
            values[row] = values[row - 1];
        }
        Ok(matrix)
    }
}
