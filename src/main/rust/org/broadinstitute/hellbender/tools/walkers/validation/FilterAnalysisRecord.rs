//! GATK 4.7.0.0 FilterAnalysisRecord.java, Concordance output path.
#![allow(non_snake_case)]
use crate::{failure::HtsResult, variant_walker::native::user};
use std::{
    fs::File,
    io::{self, BufWriter, Write},
    path::Path,
};

#[derive(Default)]
pub struct FilterAnalysisRecord {
    filter: String,
    trueNegativeCount: i32,
    falseNegativeCount: i32,
    uniqueTrueNegativeCount: i32,
    uniqueFalseNegativeCount: i32,
}

impl FilterAnalysisRecord {
    pub fn new(filter: &str) -> Self {
        Self {
            filter: filter.to_owned(),
            ..Self::default()
        }
    }

    pub fn incrementTrueNegative(&mut self) {
        self.trueNegativeCount = self.trueNegativeCount.wrapping_add(1);
    }

    pub fn incrementFalseNegative(&mut self) {
        self.falseNegativeCount = self.falseNegativeCount.wrapping_add(1);
    }

    pub fn incrementUniqueTrueNegative(&mut self) {
        self.uniqueTrueNegativeCount = self.uniqueTrueNegativeCount.wrapping_add(1);
    }

    pub fn incrementUniqueFalseNegative(&mut self) {
        self.uniqueFalseNegativeCount = self.uniqueFalseNegativeCount.wrapping_add(1);
    }

    fn composeLine(&self, out: &mut impl Write) -> io::Result<()> {
        writeln!(
            out,
            "{}\t{}\t{}\t{}\t{}",
            self.filter,
            self.trueNegativeCount,
            self.falseNegativeCount,
            self.uniqueTrueNegativeCount,
            self.uniqueFalseNegativeCount
        )
    }

    pub fn writeToFile<'a>(
        records: impl IntoIterator<Item = &'a Self>,
        outputTable: &str,
    ) -> HtsResult<()> {
        Self::writeToPath(records, Path::new(outputTable)).map_err(|_| {
            user(format!(
                "Encountered an IO exception while writing to {outputTable}."
            ))
        })
    }

    fn writeToPath<'a>(
        records: impl IntoIterator<Item = &'a Self>,
        outputTable: &Path,
    ) -> io::Result<()> {
        let mut writer = BufWriter::new(File::create(outputTable)?);
        writer.write_all(b"filter\ttn\tfn\tuniq_tn\tuniq_fn\n")?;
        for row in records {
            row.composeLine(&mut writer)?;
        }
        writer.flush()
    }
}
