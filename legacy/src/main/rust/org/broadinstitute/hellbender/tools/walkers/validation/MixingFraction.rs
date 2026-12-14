//! Sample mixing weights read and written by CalculateMixingFractions.
#![allow(non_snake_case)]
use crate::{
    data_line::DataLine,
    java_stack_trace::Site,
    record_table::{file_to_path, finish, iterator_result, non_null},
    reference_types::{exception_if, text, Failure, HtsResult},
    table_reader::{DataRow, TableReader},
    table_writer::TableWriter,
};
use jni::{objects::JObject, JNIEnv};

const COLUMNS: &[&str] = &["SAMPLE", "MIXING_FRACTION"];
const OWNER: &str = "org.broadinstitute.hellbender.tools.walkers.validation.MixingFraction";

pub struct MixingFraction {
    sample: Option<String>,
    mixingFraction: f64,
}
impl MixingFraction {
    pub fn new(sample: Option<String>, mixingFraction: f64) -> Self {
        Self {
            sample,
            mixingFraction,
        }
    }
    pub fn getSample(&self) -> Option<&str> {
        self.sample.as_deref()
    }
    pub fn getMixingFraction(&self) -> f64 {
        self.mixingFraction
    }

    pub fn readMixingFractions(env: &mut JNIEnv, file: &JObject) -> Result<Vec<Self>, Failure> {
        let site = |line| Site::new(OWNER, "readMixingFractions", "MixingFraction.java", line);
        crate::io_utils::canReadFile(env, file)
            .map_err(|error| fraction_error(env, error, &[site(40)]))?;
        env.with_local_frame(32, |env| {
            let result = (|| {
                let path = file_to_path(env, file)?;
                let mut reader = TableReader::new(env, &path)?;
                let rows = reader.toList(env, MixingFractionReader::createRecord);
                let rows = iterator_result(env, rows);
                finish(env, rows, |env| reader.close(env))
            })();
            if result.is_err() {
                for (class, why, line) in [
                    ("java/io/FileNotFoundException", "Mixing fraction table file not found.", 44),
                    ("java/io/IOException", "Could not read input table.", 46),
                ] {
                    if let Some(cause) = exception_if(env, class)? {
                        let reason = env.call_method(&cause, "getMessage", "()Ljava/lang/String;", &[])?.l()?;
                        let reason = if reason.is_null() {
                            let class = env.get_object_class(&cause)?;
                            text(env, &class, "getName")?
                        } else {
                            text(env, &reason, "toString")?
                        };
                        return Err(Failure(2, format!("Couldn't read file. Error was: {why} with exception: {reason}"))
                            .with_java_trace("org.broadinstitute.hellbender.exceptions.UserException$CouldNotReadInputFile", &[site(line)]));
                    }
                }
            }
            result.map_err(|e| fraction_error(env, e, &[site(42)]))
        })
    }
    pub fn writeMixingFractions(
        env: &mut JNIEnv,
        records: &[Self],
        file: &JObject,
    ) -> Result<(), Failure> {
        env.with_local_frame(32, |env| {
            let result = (|| {
                let path = file_to_path(env, file)?;
                if path.is_null() {
                    return Err(non_null("The path cannot be null."));
                }
                let mut writer = TableWriter::new(env, &path)?;
                let rows = records.iter().try_for_each(|record| {
                    env.with_local_frame(24, |env| {
                        writer.writeRecord(env, COLUMNS, |env, line| {
                            MixingFractionWriter::composeLine(env, record, line)
                        })
                    })
                });
                finish(env, rows, |env| writer.close(env, COLUMNS))
            })();
            if result.is_err() && exception_if(env, "java/io/IOException")?.is_some() {
                let path = text(env, file, "toString")?;
                return Err(Failure(
                    2,
                    format!(
                        "Encountered an IO exception while trying to create output file {path}."
                    ),
                )
                .with_java_trace(
                    "org.broadinstitute.hellbender.exceptions.UserException",
                    &[Site::new(
                        OWNER,
                        "writeMixingFractions",
                        "MixingFraction.java",
                        54,
                    )],
                ));
            }
            result
        })
    }
}
pub(crate) fn fraction_error(env: &mut JNIEnv, mut error: Failure, sites: &[Site]) -> Failure {
    if error.0 == 3 {
        return crate::java_stack_trace::diagnostic(env, error, sites);
    }
    if let Some(trace) = error.2.take() {
        error.2 = Some(
            sites
                .iter()
                .fold(Failure(error.0, trace), |e, s| s.native(e))
                .1,
        );
    }
    error
}
struct MixingFractionWriter;
impl MixingFractionWriter {
    fn composeLine(
        env: &mut JNIEnv,
        record: &MixingFraction,
        line: &mut DataLine,
    ) -> HtsResult<()> {
        if let Some(sample) = record.getSample() {
            line.set(COLUMNS[0], sample.to_owned())?;
        }
        line.set_double(env, COLUMNS[1], record.getMixingFraction())
    }
}
struct MixingFractionReader;
impl MixingFractionReader {
    fn createRecord(env: &mut JNIEnv, line: DataRow) -> HtsResult<MixingFraction> {
        let site = |line| {
            Site::new("org.broadinstitute.hellbender.tools.walkers.validation.MixingFraction$MixingFractionReader", "createRecord", "MixingFraction.java", line)
        };
        let sample = line.get_enum(COLUMNS[0]).map_err(|e| {
            let e = fraction_error(env, e, &[site(95), site(88)]);
            crate::table_reader::collect_record_error(env, e)
        })?;
        let value = line.getDouble_enum(env, COLUMNS[1]).map_err(|e| {
            let e = fraction_error(env, e, &[site(96), site(88)]);
            crate::table_reader::collect_record_error(env, e)
        })?;
        Ok(MixingFraction::new(Some(sample.to_owned()), value))
    }
}
