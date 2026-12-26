//! GATK 4.7.0.0 InfoConcordanceRecord and its TSV reader and writer.
#![allow(non_snake_case)]
use crate::{failure::HtsResult, variant_walker::native::user};
use ruhtsjdk::htsjdk::variant::variantcontext::VariantType;
use rupicard_jdk::java::lang::{double, j_str::JStr};
use std::{
    fs::File,
    io::{self, BufRead, BufReader, Lines, Write},
    path::Path,
};

const INFO_CONCORDANCE_COLUMN_HEADER: [&str; 5] = [
    "type",
    "eval_info_key",
    "true_info_key",
    "mean_difference",
    "std_difference",
];

pub struct InfoConcordanceRecord {
    variant_type: VariantType,
    evalKey: String,
    trueKey: String,
    mean: f64,
    std: f64,
}

impl InfoConcordanceRecord {
    pub fn new(variant_type: VariantType, eval: &str, truth: &str, mean: f64, std: f64) -> Self {
        Self {
            variant_type,
            evalKey: eval.into(),
            trueKey: truth.into(),
            mean,
            std,
        }
    }

    pub fn getVariantType(&self) -> VariantType {
        self.variant_type
    }
    pub fn getEvalKey(&self) -> &str {
        &self.evalKey
    }
    pub fn getTrueKey(&self) -> &str {
        &self.trueKey
    }
    pub fn getMean(&self) -> f64 {
        self.mean
    }
    pub fn getStd(&self) -> f64 {
        self.std
    }

    pub fn getWriter(outputTable: &Path) -> HtsResult<InfoConcordanceWriter> {
        let file = File::create(outputTable).map_err(|_| {
            user(format!(
                "Encountered an IO exception while writing from {}.",
                outputTable.display()
            ))
        })?;
        Ok(InfoConcordanceWriter {
            file,
            header_written: false,
        })
    }
}

pub struct InfoConcordanceWriter {
    file: File,
    header_written: bool,
}

impl InfoConcordanceWriter {
    fn composeLine(record: &InfoConcordanceRecord) -> String {
        format!(
            "{}\t{}\t{}\t{}\t{}\n",
            record.getVariantType(),
            record.getEvalKey(),
            record.getTrueKey(),
            double::toString(record.getMean()),
            double::toString(record.getStd())
        )
    }

    pub fn writeRecord(&mut self, record: &InfoConcordanceRecord) -> io::Result<()> {
        if !self.header_written {
            writeln!(self.file, "{}", INFO_CONCORDANCE_COLUMN_HEADER.join("\t"))?;
            self.header_written = true;
        }
        self.file.write_all(Self::composeLine(record).as_bytes())
    }
}

/// Summaries contain VCF INFO identifiers, not arbitrary free-text fields.
/// Resolve the summary columns by name, as DataLine.get(String) does.
pub struct InfoConcordanceReader {
    rows: Lines<BufReader<File>>,
    columns: [usize; 5],
    width: usize,
}

impl InfoConcordanceReader {
    pub fn new(summary: &Path) -> HtsResult<Self> {
        let mut rows = BufReader::new(File::open(summary).map_err(user)?).lines();
        let header = loop {
            let line = rows
                .next()
                .ok_or_else(|| user("Missing table header"))?
                .map_err(user)?;
            if !line.starts_with('#') {
                break line;
            }
        };
        let names: Vec<_> = header.split('\t').collect();
        let mut columns = [0; 5];
        for (index, name) in INFO_CONCORDANCE_COLUMN_HEADER.iter().enumerate() {
            columns[index] = names
                .iter()
                .position(|n| n == name)
                .ok_or_else(|| user(format!("Missing table column {name}")))?;
        }
        Ok(Self {
            rows,
            columns,
            width: names.len(),
        })
    }

    fn createRecord(&self, line: &str) -> HtsResult<InfoConcordanceRecord> {
        let row: Vec<_> = line.split('\t').collect();
        if row.len() != self.width {
            return Err(user(format!(
                "Expected {} fields, got {}",
                self.width,
                row.len()
            )));
        }
        let [kind, eval, truth, mean, std] = self.columns.map(|i| row[i]);
        Ok(InfoConcordanceRecord::new(
            VariantType::valueOf(kind).map_err(user)?,
            eval,
            truth,
            double::parseDouble(&JStr::from(mean)).map_err(user)?,
            double::parseDouble(&JStr::from(std)).map_err(user)?,
        ))
    }
}

impl Iterator for InfoConcordanceReader {
    type Item = HtsResult<InfoConcordanceRecord>;

    fn next(&mut self) -> Option<Self::Item> {
        loop {
            match self.rows.next()? {
                Ok(line) if line.starts_with('#') => continue,
                Ok(line) => return Some(self.createRecord(&line)),
                Err(err) => return Some(Err(user(err))),
            }
        }
    }
}
