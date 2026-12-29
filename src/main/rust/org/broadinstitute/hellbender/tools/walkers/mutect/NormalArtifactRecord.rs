//! NormalArtifactRecord.java
#![allow(non_snake_case)]
use crate::{
    failure::{Failure, HtsResult},
    pileup_summary_native::writeField,
    table_reader_native::TableReader,
    variant_walker::native::user,
};
use rupicard_jdk::java::lang::double;
use std::{borrow::Cow, fs::File, io::{self, BufWriter, Write}, path::Path};

const COLUMNS: &str = "normal_alt\tnormal_dp\ttumor_alt\ttumor_dp\tdownsampling\ttype";

pub(crate) struct NormalArtifactRecord {
    pub normalAltCount: i32,
    pub normalDepth: i32,
    pub tumorAltCount: i32,
    pub tumorDepth: i32,
    pub downsampling: f64,
    pub r#type: Cow<'static, str>,
}

impl NormalArtifactRecord {
    pub(crate) fn readFromFile(file: &Path) -> HtsResult<Vec<Self>> {
        TableReader::new(file)?.toList(|row| Ok(Self {
            normalAltCount: row.getInt("normal_alt")?,
            normalDepth: row.getInt("normal_dp")?,
            tumorAltCount: row.getInt("tumor_alt")?,
            tumorDepth: row.getInt("tumor_dp")?,
            downsampling: row.getDouble("downsampling")?,
            r#type: Cow::Owned(row.get("type")?.to_owned()),
        }))
    }
    pub(crate) fn writeToFile(data: &[Self], output: &Path) -> HtsResult<()> {
        let mut writer = NormalArtifactWriter::new(output)?;
        let result = writer.writeAllRecords(data);
        result.and(writer.close())
    }
}

pub(crate) struct NormalArtifactWriter<'a> {
    writer: BufWriter<File>,
    path: &'a Path,
    header: bool,
}
impl<'a> NormalArtifactWriter<'a> {
    pub(crate) fn new(path: &'a Path) -> HtsResult<Self> {
        let file = File::create(path).map_err(|_|
            user(format!("Encountered an IO exception while writing to {}.", path.display())))?;
        Ok(Self { writer: BufWriter::new(file), path, header: false })
    }
    fn error(&self) -> Failure {
        user(format!("Encountered an IO exception while writing to {}.", self.path.display()))
    }
    fn writeHeaderIfApplies(&mut self) -> io::Result<()> {
        if !self.header {
            writeln!(self.writer, "{COLUMNS}")?;
            self.header = true;
        }
        Ok(())
    }
    fn composeLine(&mut self, row: &NormalArtifactRecord) -> io::Result<()> {
        self.writeHeaderIfApplies()?;
        write!(self.writer, "{}\t{}\t{}\t{}\t{}\t", row.normalAltCount, row.normalDepth,
            row.tumorAltCount, row.tumorDepth, double::toString(row.downsampling))?;
        writeField(&mut self.writer, row.r#type.as_ref())?;
        writeln!(self.writer)
    }
    pub(crate) fn writeAllRecords(&mut self, rows: &[NormalArtifactRecord]) -> HtsResult<()> {
        for row in rows {
            self.composeLine(row).map_err(|_| self.error())?;
        }
        Ok(())
    }
    pub(crate) fn close(mut self) -> HtsResult<()> {
        self.writeHeaderIfApplies().and_then(|_| self.writer.flush()).map_err(|_| self.error())
    }
}
