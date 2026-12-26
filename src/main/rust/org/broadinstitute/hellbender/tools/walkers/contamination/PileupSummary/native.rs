//! PileupSummary and the allele-count columns shared by the local table tools.
#![allow(non_snake_case)]
use crate::{
    base_utils::simpleBaseToBaseIndex,
    failure::HtsResult,
    queryname_sam::exception,
};
use ruhtsjdk::htsjdk::variant::variantcontext::VariantContext;
use rupicard_jdk::java::lang::double;
use std::{fs::File, io::{self, BufWriter, Write}, path::Path};

pub(crate) const COLUMNS: &str = "contig\tposition\tref_count\talt_count\tother_alt_count\tallele_frequency";
pub(crate) const METADATA: &str = "#<METADATA>SAMPLE=";
pub(crate) struct PileupSummary {
    pub(crate) contig: String,
    pub(crate) position: i32,
    pub(crate) refCount: i32,
    pub(crate) altCount: i32,
    pub(crate) otherAltsCount: i32,
    pub(crate) alleleFrequency: f64,
}

impl PileupSummary {
    pub(crate) fn fromVariantContext(vc: &VariantContext, counts: &[i32; 4], af: f64) -> HtsResult<Self> {
        let count = |base| {
            let i = simpleBaseToBaseIndex(base);
            counts.get(i as usize).copied().ok_or_else(|| {
                exception("java.lang.ArrayIndexOutOfBoundsException", format!("Index {i} out of bounds for length 4"))
            })
        };
        let alt = count(vc.getAlternateAlleles()[0].getBases()[0])?;
        let reference = count(vc.getReference().getBases()[0])?;
        let total = counts.iter().fold(0_i32, |sum, &n| sum.wrapping_add(n));
        Ok(Self {
            contig: vc.getContig().to_owned(), position: vc.getStart(),
            refCount: reference, altCount: alt,
            otherAltsCount: total.wrapping_sub(alt).wrapping_sub(reference),
            alleleFrequency: af,
        })
    }
}

pub(crate) struct PileupSummaryTableWriter {
    writer: BufWriter<File>,
    header: bool,
}

pub(crate) fn writeField(writer: &mut impl Write, value: &str) -> io::Result<()> {
    // OpenCSV, QUOTE_CHARACTER = '"', ESCAPE_CHARACTER = '\\'.
    if value.contains(['\t', '\n', '\r', '"', '\\']) {
        writer.write_all(b"\"")?;
        for byte in value.bytes() {
            if matches!(byte, b'"' | b'\\') { writer.write_all(b"\\")?; }
            writer.write_all(&[byte])?;
        }
        writer.write_all(b"\"")
    } else {
        writer.write_all(value.as_bytes())
    }
}

impl PileupSummaryTableWriter {
    pub(crate) fn new(output: &Path) -> io::Result<Self> {
        Ok(Self { writer: BufWriter::new(File::create(output)?), header: false })
    }

    pub(crate) fn writeMetadata(&mut self, sample: &str) -> io::Result<()> {
        writeField(&mut self.writer, &format!("{METADATA}{sample}"))?;
        writeln!(self.writer)
    }

    fn writeHeaderIfApplies(&mut self) -> io::Result<()> {
        if !self.header {
            writeln!(self.writer, "{COLUMNS}")?;
            self.header = true;
        }
        Ok(())
    }

    pub(crate) fn writeRecord(&mut self, record: &PileupSummary) -> io::Result<()> {
        self.writeHeaderIfApplies()?;
        writeField(&mut self.writer, &record.contig)?;
        writeln!(self.writer, "\t{}\t{}\t{}\t{}\t{}", record.position, record.refCount,
            record.altCount, record.otherAltsCount, double::toString(record.alleleFrequency))
    }

    pub(crate) fn close(mut self) -> io::Result<()> {
        self.writeHeaderIfApplies()?;
        self.writer.flush()
    }
}

use crate::{
    table_reader_native::{DataLine, TableReader},
    variant_walker::native::user,
};

impl PileupSummary {
    fn createRecord(line: DataLine<'_>) -> HtsResult<Self> {
        Ok(Self {
            contig: line.get("contig")?.to_owned(),
            position: line.getInt("position")?,
            refCount: line.getInt("ref_count")?,
            altCount: line.getInt("alt_count")?,
            otherAltsCount: line.getInt("other_alt_count")?,
            alleleFrequency: line.getDouble("allele_frequency")?,
        })
    }

    pub(crate) fn readFromFile(input: &Path) -> HtsResult<Vec<Self>> {
        TableReader::new(input)?.toList(Self::createRecord)
    }

    pub(crate) fn readWithSample(input: &Path) -> HtsResult<(Option<String>, Vec<Self>)> {
        let mut reader = TableReader::new(input)?;
        let sites = reader.toList(Self::createRecord)?;
        Ok((reader.getMetadata("SAMPLE").map(str::to_owned), sites))
    }

    pub(crate) fn getTotalCount(&self) -> i32 {
        self.refCount.wrapping_add(self.altCount).wrapping_add(self.otherAltsCount)
    }

    pub(crate) fn getAltFraction(&self) -> f64 {
        let depth = self.getTotalCount();
        if depth == 0 { 0.0 } else { f64::from(self.altCount) / f64::from(depth) }
    }

    pub(crate) fn writeToFile(files: &[&Path], output: &Path) -> HtsResult<()> {
        let error = |_| user(format!("Encountered an IO exception while writing to {}.", output.display()));
        let mut writer = PileupSummaryTableWriter::new(output).map_err(error)?;
        let mut sample = String::new();
        let result = (|| {
            for (i, path) in files.iter().enumerate() {
                let mut reader = TableReader::new(path)?;
                let name = reader.getMetadata("SAMPLE");
                if i == 0 {
                    sample = name.unwrap_or("null").to_owned();
                    writer.writeMetadata(&sample).map_err(error)?;
                }
                let name = name.ok_or_else(|| exception("java.lang.NullPointerException",
                    r#"Cannot invoke "String.equals(Object)" because "thisSample" is null"#))?;
                if sample != name {
                    return Err(user(format!(
                        "Bad input: Combining PileupSummaryTables from different samples is not supported. Got samples {sample} and {name}")));
                }
                for record in reader.toList(Self::createRecord)? {
                    writer.writeRecord(&record).map_err(|_| user(format!(
                        "Encountered an IO exception while reading from {}.", path.display())))?;
                }
            }
            Ok(())
        })();
        result.and(writer.close().map_err(error))
    }
}
