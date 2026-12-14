//! The statistic name and value recorded in a Mutect2 stats table.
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

const OWNER: &str = "org.broadinstitute.hellbender.tools.walkers.mutect.MutectStats";
const READER: &str =
    "org.broadinstitute.hellbender.tools.walkers.mutect.MutectStats$MutectStatsReader";
const COLUMNS: &[&str] = &["statistic", "value"];
fn site(method: &'static str, line: i32) -> Site {
    Site::new(OWNER, method, "MutectStats.java", line)
}

pub struct MutectStats {
    statistic: Option<String>,
    value: f64,
}

pub(crate) fn at(mut error: Failure, sites: &[Site]) -> Failure {
    if let Some(trace) = error.2.as_mut() {
        *trace = sites
            .iter()
            .fold(Failure(3, std::mem::take(trace)), |e, s| s.native(e))
            .1;
    }
    error.at_runtime(sites)
}

impl MutectStats {
    pub fn new(statistic: Option<String>, value: f64) -> Self {
        Self { statistic, value }
    }
    pub fn getStatistic(&self) -> Option<&str> {
        self.statistic.as_deref()
    }
    pub fn getValue(&self) -> f64 {
        self.value
    }

    pub fn readFromFile(env: &mut JNIEnv, tableFile: &JObject) -> Result<Vec<Self>, Failure> {
        env.with_local_frame(32, |env| {
            let result = (|| {
                let path = file_to_path(env, tableFile)?;
                let constructor = [
                    Site::new(READER, "<init>", "MutectStats.java", 64),
                    site("readFromFile", 42),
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
                    .toList(env, MutectStatsReader::createRecord)
                    .map_err(|e| {
                        at(
                            crate::table_reader::collect_record_error(env, e),
                            &[site("readFromFile", 43)],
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
                site("readFromFile", 45),
            )
        })
    }

    pub fn writeToFile(
        env: &mut JNIEnv,
        records: &[Self],
        outputTable: &JObject,
    ) -> Result<(), Failure> {
        env.with_local_frame(32,|env| {
            let result=(||{
                let path=file_to_path(env,outputTable)?;
                if path.is_null(){return Err(non_null("The path cannot be null.").at_runtime(&[
                  Site::new("org.broadinstitute.hellbender.utils.Utils","nonNull","Utils.java",643),
                  Site::new("org.broadinstitute.hellbender.utils.tsv.TableWriter","<init>","TableWriter.java",142),
                  Site::new("org.broadinstitute.hellbender.tools.walkers.mutect.MutectStats$MutectStatsWriter","<init>","MutectStats.java",52),site("writeToFile",33)
                ]));}
                let mut writer=TableWriter::new(env,&path)?;
                let body=records.iter().try_for_each(|record|env.with_local_frame(24,|env|
                    writer.writeRecord(env,COLUMNS,|env,line|MutectStatsWriter::composeLine(env,record,line))
                ));
                let body=body.map_err(|e| e.at_runtime(&[
                    Site::new("org.broadinstitute.hellbender.utils.tsv.TableWriter","writeAllRecords","TableWriter.java",224),site("writeToFile",34)
                ]));
                finish(env,body,|env|writer.close(env,COLUMNS))
            })();
            translate_io(env,result,outputTable,"writing to",site("writeToFile",36))
        })
    }
}
struct MutectStatsReader;
impl MutectStatsReader {
    fn createRecord(env: &mut JNIEnv, line: DataRow) -> HtsResult<MutectStats> {
        let frames = |n| {
            [
                Site::new(READER, "createRecord", "MutectStats.java", n),
                Site::new(READER, "createRecord", "MutectStats.java", 62),
            ]
        };
        let statistic = line
            .get_enum(COLUMNS[0])
            .map_err(|e| at(e, &frames(69)))?
            .to_owned();
        let value = line
            .getDouble_enum(env, COLUMNS[1])
            .map_err(|e| at(e, &frames(70)))?;
        Ok(MutectStats::new(Some(statistic), value))
    }
}
struct MutectStatsWriter;
impl MutectStatsWriter {
    fn composeLine(env: &mut JNIEnv, record: &MutectStats, line: &mut DataLine) -> HtsResult<()> {
        if let Some(statistic) = record.getStatistic() {
            line.set(COLUMNS[0],statistic.to_owned()).map_err(|e|e.at_runtime(&[
                Site::new("org.broadinstitute.hellbender.utils.tsv.DataLine","set","DataLine.java",241),
                Site::new("org.broadinstitute.hellbender.utils.tsv.DataLine","set","DataLine.java",165),
                Site::new("org.broadinstitute.hellbender.tools.walkers.mutect.MutectStats$MutectStatsWriter","composeLine","MutectStats.java",57),
                Site::new("org.broadinstitute.hellbender.tools.walkers.mutect.MutectStats$MutectStatsWriter","composeLine","MutectStats.java",50),
                Site::new("org.broadinstitute.hellbender.utils.tsv.TableWriter","writeRecord","TableWriter.java",202)
            ]))?;
        }
        line.set_double(env, COLUMNS[1], record.getValue())
    }
}
