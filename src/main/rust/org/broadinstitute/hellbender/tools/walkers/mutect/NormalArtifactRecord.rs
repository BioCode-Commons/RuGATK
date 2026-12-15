//! A row from GetNormalArtifactData and its TSV codec.
#![allow(non_snake_case)]
use crate::{
    data_line::DataLine,
    java_stack_trace::Site,
    record_table::{at, file_to_path, finish, iterator_result, non_null, translate_io},
    reference_types::HtsResult,
    table_reader::{DataRow, TableReader},
    table_writer::TableWriter,
};
use jni::{objects::JObject, JNIEnv};

const OWNER: &str = "org.broadinstitute.hellbender.tools.walkers.mutect.NormalArtifactRecord";
const READER: &str =
    "org.broadinstitute.hellbender.tools.walkers.mutect.NormalArtifactRecord$NormalArtifactReader";
const WRITER: &str =
    "org.broadinstitute.hellbender.tools.walkers.mutect.NormalArtifactRecord$NormalArtifactWriter";
const SOURCE: &str = "NormalArtifactRecord.java";

fn site(method: &'static str, line: i32) -> Site {
    Site::new(OWNER, method, SOURCE, line)
}

struct NormalArtifactColumn;
impl NormalArtifactColumn {
    const NORMAL_ALT_COUNT: &'static str = "normal_alt";
    const NORMAL_DEPTH: &'static str = "normal_dp";
    const TUMOR_ALT_COUNT: &'static str = "tumor_alt";
    const TUMOR_DEPTH: &'static str = "tumor_dp";
    const DOWNSAMPLING: &'static str = "downsampling";
    const TYPE: &'static str = "type";
    const COLUMNS: &'static [&'static str] = &[
        Self::NORMAL_ALT_COUNT,
        Self::NORMAL_DEPTH,
        Self::TUMOR_ALT_COUNT,
        Self::TUMOR_DEPTH,
        Self::DOWNSAMPLING,
        Self::TYPE,
    ];
}

pub struct NormalArtifactRecord {
    normalAltCount: i32,
    normalDepth: i32,
    tumorAltCount: i32,
    tumorDepth: i32,
    downsampling: f64,
    r#type: String,
}

impl NormalArtifactRecord {
    pub fn new(
        normalAltCount: i32,
        normalDepth: i32,
        tumorAltCount: i32,
        tumorDepth: i32,
        downsampling: f64,
        r#type: String,
    ) -> Self {
        Self {
            normalAltCount,
            normalDepth,
            tumorAltCount,
            tumorDepth,
            downsampling,
            r#type,
        }
    }
    pub fn getNormalAltCount(&self) -> i32 {
        self.normalAltCount
    }
    pub fn getNormalDepth(&self) -> i32 {
        self.normalDepth
    }
    pub fn getTumorAltCount(&self) -> i32 {
        self.tumorAltCount
    }
    pub fn getTumorDepth(&self) -> i32 {
        self.tumorDepth
    }
    pub fn getDownsampling(&self) -> f64 {
        self.downsampling
    }
    pub fn getType(&self) -> &str {
        &self.r#type
    }

    pub fn writeToFile(env: &mut JNIEnv, records: &[Self], outputTable: &JObject) -> HtsResult<()> {
        env.with_local_frame(32, |env| {
            let result = (|| {
                let path = file_to_path(env, outputTable)?;
                let mut writer = NormalArtifactWriter::new(env, &path)
                    .map_err(|e| at(e, &[site("writeToFile", 61)]))?;
                let body = writer
                    .writeAllRecords(env, records)
                    .map_err(|e| at(e, &[site("writeToFile", 62)]));
                finish(env, body, |env| writer.close(env))
            })();
            translate_io(
                env,
                result,
                outputTable,
                "writing to",
                site("writeToFile", 64),
            )
        })
    }

    pub fn readFromFile(env: &mut JNIEnv, tableFile: &JObject) -> HtsResult<Vec<Self>> {
        env.with_local_frame(32, |env| {
            let result = (|| {
                let path = file_to_path(env, tableFile)?;
                let constructor = [
                    Site::new(READER, "<init>", SOURCE, 95),
                    site("readFromFile", 69),
                ];
                if path.is_null() {
                    return Err(at(
                        non_null("the input file cannot be null").at_runtime(&[
                            Site::new(
                                "org.broadinstitute.hellbender.utils.Utils",
                                "nonNull",
                                "Utils.java",
                                643,
                            ),
                            Site::new(
                                "org.broadinstitute.hellbender.utils.tsv.TableReader",
                                "<init>",
                                "TableReader.java",
                                161,
                            ),
                        ]),
                        &constructor,
                    ));
                }
                let mut reader = TableReader::new(env, &path).map_err(|e| at(e, &constructor))?;
                let rows = reader
                    .toList(env, NormalArtifactReader::createRecord)
                    .map_err(|e| {
                        at(
                            crate::table_reader::collect_record_error(env, e),
                            &[site("readFromFile", 70)],
                        )
                    });
                let rows = iterator_result(env, rows);
                finish(env, rows, |env| reader.close(env))
            })();
            translate_io(
                env,
                result,
                tableFile,
                "reading from",
                site("readFromFile", 72),
            )
        })
    }
}

struct NormalArtifactReader;
impl NormalArtifactReader {
    fn createRecord(env: &mut JNIEnv, dataLine: DataRow) -> HtsResult<NormalArtifactRecord> {
        use NormalArtifactColumn as Col;
        let frames = |n| {
            [
                Site::new(READER, "createRecord", SOURCE, n),
                Site::new(READER, "createRecord", SOURCE, 93),
            ]
        };
        let normalAltCount = dataLine
            .getInt_enum(env, Col::NORMAL_ALT_COUNT)
            .map_err(|e| at(e, &frames(100)))?;
        let normalDepth = dataLine
            .getInt_enum(env, Col::NORMAL_DEPTH)
            .map_err(|e| at(e, &frames(101)))?;
        let tumorAltCount = dataLine
            .getInt_enum(env, Col::TUMOR_ALT_COUNT)
            .map_err(|e| at(e, &frames(102)))?;
        let tumorDepth = dataLine
            .getInt_enum(env, Col::TUMOR_DEPTH)
            .map_err(|e| at(e, &frames(103)))?;
        let downsampling = dataLine
            .getDouble_enum(env, Col::DOWNSAMPLING)
            .map_err(|e| at(e, &frames(104)))?;
        let r#type = dataLine
            .get_enum(Col::TYPE)
            .map_err(|e| at(e, &frames(105)))?
            .to_owned();
        Ok(NormalArtifactRecord::new(
            normalAltCount,
            normalDepth,
            tumorAltCount,
            tumorDepth,
            downsampling,
            r#type,
        ))
    }
}

pub(crate) struct NormalArtifactWriter<'j>(TableWriter<'j>);
impl<'j> NormalArtifactWriter<'j> {
    pub(crate) fn new(env: &mut JNIEnv<'j>, output: &JObject) -> HtsResult<Self> {
        if output.is_null() {
            return Err(non_null("The path cannot be null.").at_runtime(&[
                Site::new(
                    "org.broadinstitute.hellbender.utils.Utils",
                    "nonNull",
                    "Utils.java",
                    643,
                ),
                Site::new(
                    "org.broadinstitute.hellbender.utils.tsv.TableWriter",
                    "<init>",
                    "TableWriter.java",
                    142,
                ),
                Site::new(WRITER, "<init>", SOURCE, 79),
            ]));
        }
        TableWriter::new(env, output).map(Self)
    }

    fn composeLine(
        env: &mut JNIEnv,
        record: &NormalArtifactRecord,
        dataLine: &mut DataLine,
    ) -> HtsResult<()> {
        use NormalArtifactColumn as Col;
        dataLine.set_long(Col::NORMAL_ALT_COUNT, i64::from(record.getNormalAltCount()))?;
        dataLine.set_long(Col::NORMAL_DEPTH, i64::from(record.getNormalDepth()))?;
        dataLine.set_long(Col::TUMOR_ALT_COUNT, i64::from(record.getTumorAltCount()))?;
        dataLine.set_long(Col::TUMOR_DEPTH, i64::from(record.getTumorDepth()))?;
        dataLine.set_double(env, Col::DOWNSAMPLING, record.getDownsampling())?;
        dataLine.set(Col::TYPE, record.getType().to_owned())
    }

    pub(crate) fn writeAllRecords(
        &mut self,
        env: &mut JNIEnv,
        records: &[NormalArtifactRecord],
    ) -> HtsResult<()> {
        for record in records {
            env.with_local_frame(24, |env| {
                self.0
                    .writeRecord(env, NormalArtifactColumn::COLUMNS, |env, line| {
                        Self::composeLine(env, record, line)
                    })
            })
            .map_err(|e| {
                at(
                    e,
                    &[Site::new(
                        "org.broadinstitute.hellbender.utils.tsv.TableWriter",
                        "writeAllRecords",
                        "TableWriter.java",
                        224,
                    )],
                )
            })?;
        }
        Ok(())
    }
    pub(crate) fn close(&mut self, env: &mut JNIEnv) -> HtsResult<()> {
        self.0.close(env, NormalArtifactColumn::COLUMNS)
    }
}
