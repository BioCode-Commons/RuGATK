//! Sample, contamination estimate and standard error in a CalculateContamination table.
#![allow(non_snake_case)]
use crate::{
    data_line::DataLine,
    java_stack_trace::Site,
    record_table::{file_to_path, finish, iterator_result, non_null, translate_io},
    reference_types::{Failure, HtsResult},
    table_reader::{DataRow, TableReader},
    table_writer::TableWriter,
};
use jni::{objects::JObject, JNIEnv};

const COLUMNS: &[&str] = &["sample", "contamination", "error"];

pub struct ContaminationRecord {
    sample: Option<String>,
    contamination: f64,
    error: f64,
}
impl ContaminationRecord {
    pub fn new(sample: Option<String>, contamination: f64, error: f64) -> Self {
        Self {
            sample,
            contamination,
            error,
        }
    }
    pub fn getSample(&self) -> Option<&str> {
        self.sample.as_deref()
    }
    pub fn getContamination(&self) -> f64 {
        self.contamination
    }
    pub fn getError(&self) -> f64 {
        self.error
    }

    pub fn writeToFile(
        env: &mut JNIEnv,
        records: &[Self],
        outputTable: &JObject,
    ) -> Result<(), Failure> {
        env.with_local_frame(32, |env| {
            let result = (|| {
                let path = file_to_path(env, outputTable)?;
                if path.is_null() {
                    return Err(non_null("The path cannot be null.").at_runtime(&[
                        Site::new("org.broadinstitute.hellbender.utils.Utils","nonNull","Utils.java",643),
                        Site::new("org.broadinstitute.hellbender.utils.tsv.TableWriter","<init>","TableWriter.java",142),
                        Site::new("org.broadinstitute.hellbender.tools.walkers.contamination.ContaminationRecord$ContaminationTableWriter","<init>","ContaminationRecord.java",60),
                        Site::new("org.broadinstitute.hellbender.tools.walkers.contamination.ContaminationRecord","writeToFile","ContaminationRecord.java",42),
                    ]));
                }
                let mut writer = TableWriter::new(env, &path)?;
                let body = records.iter().try_for_each(|record| {
                    env.with_local_frame(24, |env| {
                        writer.writeRecord(env, COLUMNS, |env, line| {
                            ContaminationTableWriter::composeLine(env, record, line)
                        })
                    })
                });
                let body=body.map_err(|e|e.at_runtime(&[
                    Site::new("org.broadinstitute.hellbender.utils.tsv.TableWriter","writeAllRecords","TableWriter.java",224),
                    Site::new("org.broadinstitute.hellbender.tools.walkers.contamination.ContaminationRecord","writeToFile","ContaminationRecord.java",43),
                ]));
                finish(env, body, |env| writer.close(env, COLUMNS))
            })();
            translate_io(env, result, outputTable, "writing to", Site::new("org.broadinstitute.hellbender.tools.walkers.contamination.ContaminationRecord", "writeToFile", "ContaminationRecord.java", 45))
        })
    }

    pub fn readFromFile(env: &mut JNIEnv, tableFile: &JObject) -> Result<Vec<Self>, Failure> {
        env.with_local_frame(32, |env| {
            let result = (|| {
                let path = file_to_path(env, tableFile)?;
                if path.is_null() {
                    return Err(non_null("the input file cannot be null"));
                }
                let mut reader = TableReader::new(env, &path)?;
                let body = reader.toList(env, ContaminationTableReader::createRecord);
                let body = iterator_result(env, body);
                finish(env, body, |env| reader.close(env))
            })();
            translate_io(env, result, tableFile, "reading from", Site::new("org.broadinstitute.hellbender.tools.walkers.contamination.ContaminationRecord", "readFromFile", "ContaminationRecord.java", 53))
        })
    }
}

struct ContaminationTableWriter;
impl ContaminationTableWriter {
    fn composeLine(
        env: &mut JNIEnv,
        record: &ContaminationRecord,
        line: &mut DataLine,
    ) -> HtsResult<()> {
        if let Some(sample) = record.getSample() {
            line.set("sample", sample.to_owned())?;
        }
        line.set_double(env, "contamination", record.getContamination())?;
        line.set_double(env, "error", record.getError())
    }
}
struct ContaminationTableReader;
impl ContaminationTableReader {
    fn createRecord(env: &mut JNIEnv, line: DataRow) -> HtsResult<ContaminationRecord> {
        Ok(ContaminationRecord::new(
            Some(line.get("sample")?.to_owned()),
            line.getDouble(env, "contamination")?,
            line.getDouble(env, "error")?,
        ))
    }
}
