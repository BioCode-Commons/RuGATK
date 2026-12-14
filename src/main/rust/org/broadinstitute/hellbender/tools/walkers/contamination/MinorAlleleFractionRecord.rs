//! Minor allele fraction and its genomic segment in a CalculateContamination table.
#![allow(non_snake_case)]
use crate::{
    data_line::DataLine,
    java_stack_trace::Site,
    record_table::{file_to_path, finish, iterator_result, non_null, translate_io},
    reference_types::{Failure, HtsResult},
    simple_interval::SimpleInterval,
    table_reader::{DataRow, TableReader},
    table_writer::TableWriter,
};
use jni::{objects::JObject, JNIEnv};
use std::collections::HashMap;

const COLUMNS: &[&str] = &["contig", "start", "end", "minor_allele_fraction"];
const SAMPLE_METADATA_TAG: &str = "SAMPLE";

pub struct MinorAlleleFractionRecord {
    segment: Option<SimpleInterval>,
    minorAlleleFraction: f64,
}
impl MinorAlleleFractionRecord {
    pub fn new(segment: Option<SimpleInterval>, minorAlleleFraction: f64) -> Self {
        Self {
            segment,
            minorAlleleFraction,
        }
    }
    fn segment_for(&self, method: &str) -> HtsResult<&SimpleInterval> {
        self.segment.as_ref().ok_or_else(|| Failure(3, format!("java.lang.NullPointerException: Cannot invoke \"org.broadinstitute.hellbender.utils.SimpleInterval.{method}()\" because \"this.segment\" is null")))
    }
    pub fn getContig(&self) -> Result<&str, Failure> {
        Ok(self.segment_for("getContig")?.getContig())
    }
    pub fn getStart(&self) -> Result<i32, Failure> {
        Ok(self.segment_for("getStart")?.getStart())
    }
    pub fn getEnd(&self) -> Result<i32, Failure> {
        Ok(self.segment_for("getEnd")?.getEnd())
    }
    pub fn getSegment(&self) -> Option<&SimpleInterval> {
        self.segment.as_ref()
    }
    pub fn getMinorAlleleFraction(&self) -> f64 {
        self.minorAlleleFraction
    }

    pub fn writeToFile(
        env: &mut JNIEnv,
        sample: Option<&str>,
        records: &[Self],
        outputTable: &JObject,
    ) -> Result<(), Failure> {
        env.with_local_frame(32, |env| {
            let result = (|| {
                let path = file_to_path(env, outputTable)?;
                if path.is_null() {
                    return Err(non_null("The path cannot be null."));
                }
                let mut writer = TableWriter::new(env, &path)?;
                let body = (|| {
                    let sample =
                        sample.ok_or_else(|| non_null("Null object is not allowed here.").at_runtime(&[
                            Site::new("org.broadinstitute.hellbender.utils.Utils","nonNull","Utils.java",643),
                            Site::new("org.broadinstitute.hellbender.utils.Utils","nonNull","Utils.java",631),
                            Site::new("org.broadinstitute.hellbender.utils.tsv.TableWriter","writeMetadata","TableWriter.java",183),
                            Site::new("org.broadinstitute.hellbender.tools.walkers.contamination.MinorAlleleFractionRecord", "writeToFile", "MinorAlleleFractionRecord.java", 48),
                        ]))?;
                    writer.writeMetadata(env, SAMPLE_METADATA_TAG, sample)?;
                    records.iter().try_for_each(|record| {
                        env.with_local_frame(24, |env| {
                            writer.writeRecord(env, COLUMNS, |env, line| {
                                MinorAlleleFractionTableWriter::composeLine(env, record, line)
                            })
                        })
                    })
                })();
                finish(env, body, |env| writer.close(env, COLUMNS))
            })();
            translate_io(env, result, outputTable, "writing to", Site::new("org.broadinstitute.hellbender.tools.walkers.contamination.MinorAlleleFractionRecord", "writeToFile", "MinorAlleleFractionRecord.java", 51))
        })
    }

    pub fn readFromFile(
        env: &mut JNIEnv,
        tableFile: &JObject,
    ) -> Result<(Option<String>, Vec<Self>), Failure> {
        env.with_local_frame(32, |env| {
            let path = file_to_path(env, tableFile)?;
            Self::readFromPath(env, &path)
        })
    }
    pub fn readFromPath(
        env: &mut JNIEnv,
        tablePath: &JObject,
    ) -> Result<(Option<String>, Vec<Self>), Failure> {
        env.with_local_frame(32, |env| {
            let result = (|| {
                let mut reader = MinorAlleleFractionTableReader::new(env, tablePath)?;
                let body = reader.toList(env).map(|records| {
                    (
                        reader.getMetadata().get(SAMPLE_METADATA_TAG).cloned(),
                        records,
                    )
                });
                finish(env, body, |env| reader.close(env))
            })();
            translate_io(env, result, tablePath, "reading from", Site::new("org.broadinstitute.hellbender.tools.walkers.contamination.MinorAlleleFractionRecord", "readFromPath", "MinorAlleleFractionRecord.java", 64))
        })
    }
}

struct MinorAlleleFractionTableWriter;
impl MinorAlleleFractionTableWriter {
    fn composeLine(
        env: &mut JNIEnv,
        record: &MinorAlleleFractionRecord,
        line: &mut DataLine,
    ) -> HtsResult<()> {
        let segment = record.getSegment().ok_or_else(|| Failure(3,"java.lang.NullPointerException: Cannot invoke \"org.broadinstitute.hellbender.utils.SimpleInterval.getContig()\" because \"segment\" is null".to_owned()))?;
        line.set("contig", segment.getContig().to_owned())?;
        line.set_long("start", segment.getStart().into())?;
        line.set_long("end", segment.getEnd().into())?;
        line.set_double(
            env,
            "minor_allele_fraction",
            record.getMinorAlleleFraction(),
        )
    }
}

pub struct MinorAlleleFractionTableReader<'j>(TableReader<'j>);
impl<'j> MinorAlleleFractionTableReader<'j> {
    pub fn new(env: &mut JNIEnv<'j>, path: &JObject) -> Result<Self, Failure> {
        if path.is_null() {
            return Err(non_null("the input file cannot be null"));
        }
        Ok(Self(TableReader::new(env, path)?))
    }
    fn createRecord(env: &mut JNIEnv, line: DataRow) -> HtsResult<MinorAlleleFractionRecord> {
        let contig = line.get("contig")?;
        let start = line.getInt(env, "start")?;
        let end = line.getInt(env, "end")?;
        let maf = line.getDouble(env, "minor_allele_fraction")?;
        let segment =
            SimpleInterval::new(Some(contig), start, end).map_err(|e| Failure(3, e.to_string()))?;
        Ok(MinorAlleleFractionRecord::new(Some(segment), maf))
    }
    pub fn toList(&mut self, env: &mut JNIEnv) -> Result<Vec<MinorAlleleFractionRecord>, Failure> {
        let result = self.0.toList(env, Self::createRecord);
        iterator_result(env, result)
    }
    pub fn getMetadata(&self) -> &HashMap<String, String> {
        &self.0.metadata
    }
    pub fn close(&self, env: &mut JNIEnv) -> Result<(), Failure> {
        self.0.close(env)
    }
}
