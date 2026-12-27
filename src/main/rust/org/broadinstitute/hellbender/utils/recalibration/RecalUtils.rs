//! Per-read BQSR covariate computation from GATK RecalUtils.
use crate::{
    covariate_key_cache::CovariateKeyCache,
    per_read_covariate_matrix::{MatrixStorage, PerReadCovariateMatrix},
    standard_covariate_list::{StandardCovariateList, StandardRead},
};
use std::hash::Hash;

#[cfg(feature = "jvm-free")]
#[allow(non_snake_case)]
pub(crate) fn generatePlots(
    csvFile: &std::path::Path,
    maybeGzipedExampleReportFile: &std::path::Path,
    output: &std::path::Path,
    tmp: Option<&std::path::Path>,
) -> crate::failure::HtsResult<()> {
    use crate::{
        r_script_executor::RScriptExecutor,
        train_variant_annotations_model::TemporaryFiles,
        variant_walker::native::user,
    };
    use ruhtsjdk::htsjdk::samtools::util::IOUtil;
    use rupicard_jdk::java::io::file::absolute;
    // IOUtils.gunzipToTempIfNeeded tests the literal ".gz" suffix. Keep the
    // uncompressed report alive until R finishes reading its argument table.
    let mut unzipped;
    let path;
    let exampleReportFile = if maybeGzipedExampleReportFile.as_os_str().as_encoded_bytes().ends_with(b".gz") {
        unzipped = TemporaryFiles::create(tmp)?;
        path = unzipped.path("unzippedFile", "tmp");
        let mut input = IOUtil::openGzipFileForReading(maybeGzipedExampleReportFile).map_err(user)?;
        let mut file = std::fs::File::create(&path).map_err(user)?;
        std::io::copy(&mut input, &mut file).map_err(user)?;
        path.as_path()
    } else {
        maybeGzipedExampleReportFile
    };
    let mut executor = RScriptExecutor::new();
    executor.addScript("BQSR.R", include_bytes!(concat!(
        env!("CARGO_MANIFEST_DIR"),
        "/src/main/resources/org/broadinstitute/hellbender/utils/recalibration/BQSR.R"
    )));
    executor.addArgs([
        absolute(csvFile).map_err(user)?,
        absolute(exampleReportFile).map_err(user)?,
        absolute(output).map_err(user)?,
    ]);
    executor.exec(tmp).map_err(RScriptExecutor::messageOnly)?;
    Ok(())
}

#[cfg(feature = "jvm-free")]
#[allow(non_snake_case)]
pub(crate) fn generateCsv(
    out: &mut impl std::io::Write,
    reports: &[(&str, crate::recalibration_report::CovariateReport)],
) -> crate::failure::HtsResult<()> {
    use crate::variant_walker::native::user;
    // CsvPrinter in 4.7.0.0 always uses the first report's read-group
    // covariate to decode integer keys, even for subsequent reports.
    let groups = &reports.first().ok_or("no reports")?.1.groups;
    writeln!(out,"ReadGroup,CovariateValue,CovariateName,EventType,Observations,Errors,EmpiricalQuality,AverageReportedQuality,Accuracy,Recalibration")
        .map_err(user)?;
    for (mode, report) in reports {
        writeCsv(out, report, mode, groups)?;
    }
    out.flush().map_err(user)
}

#[cfg(feature = "jvm-free")]
#[allow(non_snake_case)]
fn writeCsv(
    out: &mut impl std::io::Write,
    report: &crate::recalibration_report::CovariateReport,
    mode: &str,
    groups: &[String],
) -> crate::failure::HtsResult<()> {
    use crate::{recal_datum::RecalDatum, variant_walker::native::user};
    use std::collections::BTreeMap;
    // NestedIntegerArray.getAllLeaves visits read group, covariate index,
    // encoded key and event order. QualityScore uses covariates.size() (4).
    // ReportTable iteration visits all qualities of a group in numeric order:
    // preserve that order of additions when collapsing the quality axis.
    let mut deltaTable = BTreeMap::<(usize, usize, i32, usize), RecalDatum>::new();
    let ids = report
        .groups
        .iter()
        .enumerate()
        .map(|(i, s)| (s.encode_utf16().collect::<Vec<_>>(), i))
        .collect::<BTreeMap<_, _>>();
    for (key, datum) in report.qualityScores.iter().chain(&report.additional) {
        let group = *ids
            .get(&key.readGroup)
            .ok_or("Missing read group in RecalTable0")?;
        let (index, value) = match key.covariateName.as_str() {
            "" => (4, i32::from(key.quality)),
            "Context" => (
                2,
                crate::context_covariate::keyFromContext(key.covariateValue.as_bytes()),
            ),
            "Cycle" => (
                3,
                crate::cycle_covariate::keyFromCycle(
                    key.covariateValue.parse().map_err(user)?,
                    report.arguments.MAXIMUM_CYCLE_VALUE,
                )
                .map_err(user)?,
            ),
            _ => return Err(user("Unsupported recalibration covariate.")),
        };
        let event = match key.event {
            'M' => 0,
            'I' => 1,
            'D' => 2,
            _ => return Err(user("Invalid event type.")),
        };
        deltaTable
            .entry((group, index, value, event))
            .and_modify(|v| v.combine(datum))
            .or_insert(*datum);
    }
    for ((group, index, key, event), mut datum) in deltaTable {
        let readGroup = groups.get(group).ok_or_else(|| {
            crate::queryname_sam::exception(
                "java.lang.IllegalStateException",
                format!("missing key {group}"),
            )
        })?;
        let (name, value) = match index {
            2 => (
                "Context",
                crate::context_covariate::contextFromKey(key).map_err(user)?,
            ),
            3 => (
                "Cycle",
                crate::cycle_covariate::cycleFromKey(key).to_string(),
            ),
            _ => ("QualityScore", key.to_string()),
        };
        let kind = ["Base Substitution", "Base Insertion", "Base Deletion"][event];
        writeln!(
            out,
            "{readGroup},{value},{name},{kind},{},{mode}",
            datum.stringForCSV()
        )
        .map_err(user)?;
    }
    Ok(())
}

#[cfg(feature = "jvm-free")]
#[allow(non_snake_case)]
pub(crate) fn combineTables(
    target: &mut crate::recalibration_tables::ReportTable,
    other: crate::recalibration_tables::ReportTable,
) {
    for (key, datum) in other {
        target
            .entry(key)
            .and_modify(|current| current.combine(&datum))
            .or_insert(datum);
    }
}

#[cfg(feature = "jvm-free")]
#[allow(non_snake_case)]
pub(crate) fn generateReportTables(
    tables: [crate::recalibration_tables::ReportTable; 3],
) -> [crate::gatk_report_table::GATKReportTable; 3] {
    use crate::{
        annotation_utils_native::{formatFourDecimals, formatTwoDecimals},
        covariate::Covariate,
        gatk_report_table::GATKReportTable,
        quality_score_covariate::QualityScoreCovariate,
        read_group_covariate::ReadGroupCovariate,
    };
    let groupName = <ReadGroupCovariate<String> as Covariate>::parseNameForReport();
    let qualityName = <QualityScoreCovariate as Covariate>::parseNameForReport();
    let mut output = [
        GATKReportTable::new(
            "RecalTable0",
            "",
            &[
                (groupName, "%s"),
                ("EventType", "%s"),
                ("EmpiricalQuality", "%.4f"),
                ("EstimatedQReported", "%.4f"),
                ("Observations", "%d"),
                ("Errors", "%.2f"),
            ],
        ),
        GATKReportTable::new(
            "RecalTable1",
            "",
            &[
                (groupName, "%s"),
                (qualityName, "%d"),
                ("EventType", "%s"),
                ("EmpiricalQuality", "%.4f"),
                ("Observations", "%d"),
                ("Errors", "%.2f"),
            ],
        ),
        GATKReportTable::new(
            "RecalTable2",
            "",
            &[
                (groupName, "%s"),
                (qualityName, "%d"),
                ("CovariateValue", "%s"),
                ("CovariateName", "%s"),
                ("EventType", "%s"),
                ("EmpiricalQuality", "%.4f"),
                ("Observations", "%d"),
                ("Errors", "%.2f"),
            ],
        ),
    ];
    for (index, table) in tables.into_iter().enumerate() {
        for (key, mut datum) in table {
            let mut row = Vec::with_capacity(if index == 2 { 8 } else { 6 });
            row.push(String::from_utf16_lossy(&key.readGroup));
            if index != 0 {
                row.push(Covariate::<String>::formatKey(&QualityScoreCovariate, key.quality.into()));
            }
            if index == 2 {
                row.extend([key.covariateValue, key.covariateName]);
            }
            row.push(key.event.to_string());
            row.push(formatFourDecimals(
                datum.getEmpiricalQuality(datum.reportedQuality),
            ));
            if index == 0 {
                row.push(formatFourDecimals(datum.reportedQuality));
            }
            row.push(datum.numObservations.to_string());
            row.push(formatTwoDecimals(datum.getNumMismatches()));
            output[index].addRow(row);
        }
    }
    output
}
#[allow(non_snake_case)]
pub fn computeCovariates<T: Eq + Hash + Clone, R: StandardRead<T>, S: MatrixStorage>(
    read: &mut R,
    covariates: &StandardCovariateList<T>,
    recordIndelValues: bool,
    keyCache: Option<&mut CovariateKeyCache<S::Cube>>,
    storage: &mut S,
) -> Result<PerReadCovariateMatrix<S::Cube>, R::Error>
where
    R::Error: From<S::Error>,
{
    let mut table = PerReadCovariateMatrix::new(
        read.length()?,
        StandardCovariateList::<T>::SIZE,
        keyCache,
        storage,
    )?;
    covariates.populatePerReadCovariateMatrix(read, &mut table, recordIndelValues, storage)?;
    Ok(table)
}

use crate::{
    recal_datum::{DatumError, RecalDatum},
    recalibration_tables::TableAccess,
};

pub fn increment_or_create(
    slot: &mut Option<RecalDatum>,
    qual: i8,
    error: f64,
) -> Result<(), DatumError> {
    match slot {
        Some(datum) => datum.increment(1, error),
        None => *slot = Some(RecalDatum::new(1, error, qual)?),
    }
    Ok(())
}

#[allow(non_snake_case)]
pub fn incrementDatum3keys<T: TableAccess>(
    tables: &mut T,
    table: T::Table,
    qual: i8,
    error: f64,
    keys: [i32; 3],
) -> Result<(), T::Error> {
    tables.update(table, &keys, qual, error)
}

#[allow(non_snake_case)]
pub fn incrementDatum4keys<T: TableAccess>(
    tables: &mut T,
    table: T::Table,
    qual: i8,
    error: f64,
    keys: [i32; 4],
) -> Result<(), T::Error> {
    tables.update(table, &keys, qual, error)
}
