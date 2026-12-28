//! Decode the substitution data used by ApplyBQSR. Empirical qualities are
//! recomputed with the conditional prior, never copied out of report rows.
#![allow(non_snake_case)]
use crate::{
    covariate::Covariate,
    cycle_covariate::CycleCovariate,
    failure::{Failure, HtsResult},
    gatk_report::GATKReport,
    gatk_report_data_type::{GATKReportDataType, Value},
    gatk_report_table::Row,
    quality_score_covariate::QualityScoreCovariate,
    quantization_info::QuantizationInfo,
    recal_datum::RecalDatum,
    recalibration_arguments::RecalibrationArgumentCollection,
    variant_walker::native::user,
};
use crate::{
    gatk_report_table::GATKReportTable,
    recalibration_tables::{ReportKey, ReportTable},
};
use rupicard_jdk::java::lang::{integer::parseInt, j_str::JStr};
use std::collections::HashMap;

// A two-base context has a key below 256. Common read cycles and short
// contexts fit a directly indexed row. Longer contexts remain sparse.
#[derive(Default)]
pub(crate) struct CovariateDatums {
    row: Vec<Option<RecalDatum>>,
    large: HashMap<i32, RecalDatum>,
}
impl CovariateDatums {
    fn insert(&mut self, key: i32, datum: RecalDatum) {
        if (0..4096).contains(&key) {
            let i = key as usize;
            if self.row.len() <= i {
                self.row.resize(i + 1, None);
            }
            self.row[i] = Some(datum);
        } else {
            self.large.insert(key, datum);
        }
    }
    #[inline]
    pub(crate) fn get(&mut self, key: i32) -> Option<&mut RecalDatum> {
        if (0..4096).contains(&key) {
            self.row.get_mut(key as usize)?.as_mut()
        } else if key < 0 {
            None
        } else {
            self.large.get_mut(&key)
        }
    }
}
#[derive(Default)]
pub(crate) struct QualityDatums {
    pub(crate) score: Option<RecalDatum>,
    pub(crate) context: CovariateDatums,
    pub(crate) cycle: CovariateDatums,
}
pub(crate) struct GroupDatums {
    pub(crate) datum: Option<RecalDatum>,
    pub(crate) quality: Vec<QualityDatums>,
}
pub(crate) struct RecalibrationReport {
    pub(crate) arguments: RecalibrationArgumentCollection,
    pub(crate) quantization: QuantizationInfo,
    pub(crate) groups: HashMap<String, GroupDatums>,
}
fn invalidNumber(value: Value<'_>, expected: &str) -> Failure {
    let class = GATKReportDataType::fromObject(value);
    Failure(
        3,
        format!(
            "org.broadinstitute.hellbender.exceptions.GATKException: Object {value} is expected to be {expected}: class java.lang.{class:?}"
        ),
    )
}
fn asDouble(value: Value<'_>) -> HtsResult<f64> {
    match value {
        Value::Decimal(n) => Ok(n),
        Value::Integer(n) => Ok(n as f64),
        _ => Err(invalidNumber(value, "either a double, long or integer but it's not either")),
    }
}
fn asLong(value: Value<'_>) -> HtsResult<i64> {
    match value {
        Value::Integer(n) => Ok(n),
        // Rust's saturating float-to-integer cast agrees with Double.longValue().
        Value::Decimal(n) => Ok(n as i64),
        _ => Err(invalidNumber(value, "a long but it's not")),
    }
}
fn getRecalDatum(row: &Row, reported: f64) -> HtsResult<RecalDatum> {
    let observations = asLong(row.getObject("Observations")?)?;
    let errors = asDouble(row.getObject("Errors")?)?;
    let mut datum = RecalDatum::new(observations, errors, 1)
        .map_err(|_| user("Invalid recalibration datum."))?;
    datum.reportedQuality = reported;
    Ok(datum)
}

/// AnalyzeCovariates aggregates all event types, including insertion and
/// deletion datums that ApplyBQSR's substitution-only table does not retain.
pub(crate) struct CovariateReport {
    pub(crate) arguments: RecalibrationArgumentCollection,
    pub(crate) groups: Vec<String>,
    pub(crate) qualityScores: ReportTable,
    pub(crate) additional: ReportTable,
}

impl RecalibrationReport {
    pub(crate) fn forCovariates(path: &str) -> HtsResult<CovariateReport> {
        let input = crate::extract_original_alignment_records_by_name_spark::readNameFile(path)?;
        let report = GATKReport::loadReport(&input)?;
        let groups = report.getReadGroups()?;
        let arguments = RecalibrationArgumentCollection::initializeComparisonArguments(
            report.getTable("Arguments")?,
        )?;
        let _ = QuantizationInfo::initializeQuantizationTable(report.getTable("Quantized")?)?;
        let _ = Self::parseReportTable(report.getTable("RecalTable0")?, 0, &arguments)?;
        let qualityScores = Self::parseReportTable(report.getTable("RecalTable1")?, 1, &arguments)?;
        let additional = Self::parseReportTable(report.getTable("RecalTable2")?, 2, &arguments)?;
        Ok(CovariateReport {
            arguments,
            groups,
            qualityScores,
            additional,
        })
    }

    pub(crate) fn gatherReportsIntoOneFile(
        inputs: &[String],
        output: &std::path::Path,
    ) -> HtsResult<()> {
        use std::io::{BufWriter, Write};
        // Java opens the stream before loading the first table. Preserve the
        // empty output file when gathering fails on an unreadable report.
        let file = std::fs::File::create(output).map_err(|e| {
            user(format!(
                "Could not create output file {}: {e}",
                output.display()
            ))
        })?;
        let mut stream = BufWriter::new(file);
        let report = Self::gatherReports(inputs)?;
        report
            .print(&mut stream)
            .and_then(|_| stream.flush())
            .map_err(|e| user(e.to_string()))
    }

    fn gatherReports(inputs: &[String]) -> HtsResult<GATKReport> {
        // Key by the actual group string so that missing groups never shift
        // another file's integer covariate indices. Each report is read once.
        let mut first = None;
        let mut tables: [ReportTable; 3] = Default::default();
        for (index, raw) in inputs.iter().enumerate() {
            let bytes = crate::extract_original_alignment_records_by_name_spark::readNameFile(raw)?;
            let mut report = GATKReport::loadReport(&bytes)?;
            let rac = RecalibrationArgumentCollection::initializeArgumentCollectionTable(
                report.getTable("Arguments")?,
            )?;
            let _ = QuantizationInfo::initializeQuantizationTable(report.getTable("Quantized")?)?;
            let dimensions = Self::additionalDimensions(&rac)?;
            let parsed = [
                Self::parseReportTable(report.getTable("RecalTable0")?, 0, &rac)?,
                Self::parseReportTable(report.getTable("RecalTable1")?, 1, &rac)?,
                Self::parseReportTable(report.getTable("RecalTable2")?, 2, &rac)?,
            ];
            if let Some((_, expected)) = &first {
                Self::combine(&mut tables, parsed, *expected, dimensions, &inputs[index + 1..])?;
            } else {
                first = Some((report.removeTable("Arguments")?, dimensions));
                tables = parsed;
            }
        }
        if tables.iter().all(ReportTable::is_empty) {
            return Err(crate::queryname_sam::exception(
                "org.broadinstitute.hellbender.exceptions.GATKException",
                "there is no usable data in any input file",
            ));
        }
        let (arguments, _) = first.ok_or("Cannot gather an empty list of inputs")?;
        let levels = RecalibrationArgumentCollection::quantizingLevels(&arguments)?;
        let quantization = QuantizationInfo::new(&mut tables[1], levels);
        Ok(GATKReport::fromTables(
            [arguments, quantization.generateReportTable()]
                .into_iter()
                .chain(crate::recal_utils::generateReportTables(tables)),
        ))
    }

    // RecalibrationTables builds a distinct table for each additional
    // covariate, in StandardCovariateList order (context, then cycle).
    fn additionalDimensions(rac: &RecalibrationArgumentCollection) -> HtsResult<[i32; 2]> {
        use crate::context_covariate::{maximumKeyValue, ContextSize};
        let mismatches = rac.MISMATCHES_CONTEXT_SIZE;
        let indels = rac.INDELS_CONTEXT_SIZE;
        for (key, size) in [("mismatches_context_size", mismatches), ("indels_context_size", indels)] {
            if size > 13 {
                return Err(Failure(1, format!("Argument {key} has a bad value: context size cannot be bigger than 13, but was {size}")));
            }
        }
        let (Some(m), Some(i)) = (ContextSize::new(mismatches), ContextSize::new(indels)) else {
            return Err(Failure(1, format!("Context size must be positive. Mismatches: {mismatches} Indels: {indels}")));
        };
        let cycles = CycleCovariate { maximum_cycle_value: rac.MAXIMUM_CYCLE_VALUE };
        Ok([maximumKeyValue(m, i) + 1, cycles.maximumKeyValue().wrapping_add(1)])
    }

    fn combine(
        tables: &mut [ReportTable; 3],
        other: [ReportTable; 3],
        expected: [i32; 2],
        incoming: [i32; 2],
        remaining: &[String],
    ) -> HtsResult<()> {
        if other.iter().all(ReportTable::is_empty) {
            return Ok(());
        }
        if let Some((left, right)) = expected.into_iter().zip(incoming).find(|(a, b)| a != b) {
            // Java allocates every table with the union of all read groups.
            // Sparse keys only need its size for this exact diagnostic. Avoid
            // a second pass over all the reports on successful gathers.
            let mut groups = tables[0].keys().chain(other[0].keys())
                .map(|key| key.readGroup.clone()).collect::<std::collections::HashSet<_>>();
            for path in remaining {
                let bytes = crate::extract_original_alignment_records_by_name_spark::readNameFile(path)?;
                let report = GATKReport::loadReport(&bytes)?;
                groups.extend(report.getReadGroups()?.iter().map(|s| s.encode_utf16().collect::<Vec<_>>()));
            }
            let n = groups.len();
            let q = QualityScoreCovariate::maximumKeyValue() + 1;
            let events = crate::event_type::EventType::BASE_DELETION as i32 + 1;
            return Err(crate::queryname_sam::exception(
                "java.lang.IllegalArgumentException",
                format!("Table1 {n},{q},{left},{events} not equal to {n},{q},{right},{events}"),
            ));
        }
        for (table, source) in tables.iter_mut().zip(other) {
            crate::recal_utils::combineTables(table, source);
        }
        Ok(())
    }

    fn parseReportTable(
        table: &GATKReportTable,
        index: usize,
        rac: &RecalibrationArgumentCollection,
    ) -> HtsResult<ReportTable> {
        let mut result = ReportTable::new();
        let cycles = CycleCovariate {
            maximum_cycle_value: rac.MAXIMUM_CYCLE_VALUE,
        };
        let maxQuality = Covariate::<String>::maximumKeyValue(&QualityScoreCovariate);
        for row in table.rows() {
            let event = match row.get("EventType")? {
                "M" => 'M',
                "I" => 'I',
                "D" => 'D',
                other => return Err(user(format!("Unknown recalibration event type {other}"))),
            };
            let quality = if index == 0 {
                0
            } else {
                row.get("QualityScore")?
                    .parse::<u8>()
                    .ok()
                    .filter(|&n| i32::from(n) <= maxQuality)
                    .ok_or("Quality outside SAM range")?
            };
            let reported = if index == 0 {
                asDouble(row.getObject("EstimatedQReported")?)?
            } else {
                f64::from(quality)
            };
            let mut key = ReportKey {
                readGroup: row.get("ReadGroup")?.encode_utf16().collect(),
                quality,
                event,
                covariateValue: String::new(),
                covariateName: String::new(),
            };
            if index == 2 {
                let raw = row.get("CovariateValue")?;
                let name = row.get("CovariateName")?;
                key.covariateName = name.into();
                key.covariateValue = match name {
                    "Cycle" => {
                        let cycle =
                            parseInt(&JStr::from(raw)).map_err(|_| user("Invalid cycle."))?;
                        Covariate::<String>::keyFromValue(&cycles, &cycle).map_err(user)?;
                        cycle.to_string()
                    }
                    "Context"
                        if raw
                            .as_bytes()
                            .iter()
                            .all(|b| matches!(b, b'A' | b'C' | b'T' | b'G')) =>
                    {
                        raw.to_owned()
                    }
                    other => return Err(Failure(69, format!("Unsupported covariate: {other}"))),
                };
            }
            result.insert(key, getRecalDatum(&row, reported)?);
        }
        Ok(result)
    }
    pub(crate) fn new(bytes: &[u8]) -> HtsResult<Self> {
        Self::fromReport(GATKReport::loadReport(bytes)?)
    }

    pub(crate) fn fromReport(report: GATKReport) -> HtsResult<Self> {
        let arguments = RecalibrationArgumentCollection::initializeArgumentCollectionTable(
            report.getTable("Arguments")?,
        )?;
        let quantization =
            QuantizationInfo::initializeQuantizationTable(report.getTable("Quantized")?)?;
        let cycles = CycleCovariate {
            maximum_cycle_value: arguments.MAXIMUM_CYCLE_VALUE,
        };
        let maxQuality = Covariate::<String>::maximumKeyValue(&QualityScoreCovariate);
        let mut groups = report
            .getReadGroups()?
            .into_iter()
            .map(|name| {
                (
                    name,
                    GroupDatums {
                        datum: None,
                        quality: (0..=maxQuality).map(|_| QualityDatums::default()).collect(),
                    },
                )
            })
            .collect::<HashMap<_, _>>();
        for table in ["RecalTable0", "RecalTable1", "RecalTable2"] {
            for row in report.getTable(table)?.rows() {
                match row.get("EventType")? {
                    "M" => (),
                    "I" | "D" => continue,
                    other => return Err(user(format!("Unknown recalibration event type {other}"))),
                }
                let group = groups
                    .get_mut(row.get("ReadGroup")?)
                    .ok_or("Read group absent from RecalTable0")?;
                if table == "RecalTable0" {
                    let reported = asDouble(row.getObject("EstimatedQReported")?)?;
                    group.datum = Some(getRecalDatum(&row, reported)?);
                    continue;
                }
                let q = row
                    .get("QualityScore")?
                    .parse::<usize>()
                    .map_err(|_| user("Invalid quality score."))?;
                let quality = group
                    .quality
                    .get_mut(q)
                    .ok_or("Quality outside SAM range")?;
                let datum = getRecalDatum(&row, q as f64)?;
                if table == "RecalTable1" {
                    quality.score = Some(datum);
                    continue;
                }
                let raw = row.get("CovariateValue")?;
                match row.get("CovariateName")? {
                    "Cycle" => {
                        let cycle =
                            parseInt(&JStr::from(raw)).map_err(|_| user("Invalid cycle."))?;
                        let index = Covariate::<String>::keyFromValue(&cycles, &cycle)
                            .map_err(user)?;
                        quality.cycle.insert(index, datum);
                    }
                    "Context" => {
                        let key = crate::context_covariate::keyFromContext(raw.as_bytes());
                        quality.context.insert(key, datum);
                    }
                    other => return Err(Failure(69, format!("Unsupported covariate: {other}"))),
                }
            }
        }
        Ok(Self {
            arguments,
            quantization,
            groups,
        })
    }
}
