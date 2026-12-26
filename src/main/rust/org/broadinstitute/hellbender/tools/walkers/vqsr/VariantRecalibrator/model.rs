//! VQSR model tables in GATKReport v1.1 format.
#![allow(non_snake_case)]
use crate::{
    failure::{Failure, HtsResult},
    gatk_report::GATKReport,
    gatk_report_table::GATKReportTable as Table,
    gaussian_mixture_model::GaussianMixtureModel as Model,
    queryname_sam::exception,
    variant_data_manager::VariantDataManager,
    variant_walker::native::user,
};
use ruhtsjdk::htsjdk::io::{HtsPath, IOPath};
use rupicard_jdk::java::lang::{double, j_str::JStr};
use std::{
    fs::File,
    io::{BufWriter, Write},
};

const FORMAT: &str = "%.16E";

/// Java Formatter rounds the JDK decimal digits half up, then pads to 16
/// fractional digits. Binary formatting can expose different trailing bits.
fn formatModelValue(value: f64) -> String {
    if !value.is_finite() {
        return double::toString(value);
    }
    let sign = if value.is_sign_negative() { "-" } else { "" };
    if value == 0. {
        return format!("{sign}0.0000000000000000E+00");
    }
    let text = double::toString(value.abs());
    let (mantissa, shift) = text.split_once('E').map_or((text.as_str(), 0), |(m, e)| {
        (m, e.parse::<i32>().expect("JDK exponent"))
    });
    let point = mantissa.find('.').unwrap_or(mantissa.len()) as i32;
    let mut digits = mantissa.bytes().filter(|&c| c != b'.').peekable();
    let mut exponent = point + shift - 1;
    while digits.peek() == Some(&b'0') {
        digits.next();
        exponent -= 1;
    }
    let mut significant = 0u64;
    for _ in 0..17 {
        significant = significant * 10 + u64::from(digits.next().unwrap_or(b'0') - b'0');
    }
    if digits.next().is_some_and(|c| c >= b'5') {
        significant += 1;
        if significant == 100_000_000_000_000_000 {
            significant /= 10;
            exponent += 1;
        }
    }
    format!(
        "{sign}{}.{:016}E{exponent:+03}",
        significant / 10_000_000_000_000_000,
        significant % 10_000_000_000_000_000
    )
}

fn makeVectorTable(
    name: &str,
    description: &str,
    first: &str,
    label: &str,
    keys: impl Iterator<Item = String>,
    values: impl Iterator<Item = f64>,
) -> Table {
    let mut table = Table::new(name, description, &[(first, "%s"), (label, FORMAT)]);
    for (key, value) in keys.zip(values) {
        table.addRow(vec![key, formatModelValue(value)]);
    }
    table
}

fn makeMeansTable(model: &Model, keys: &[String], kind: &str) -> Table {
    let mut columns = vec![("Gaussian", "%s")];
    columns.extend(keys.iter().map(|k| (k.as_str(), FORMAT)));
    let mut table=Table::new(&format!("{kind}ModelMeans"),&format!("Vector of annotation values to describe the (normalized) mean for each Gaussian in the {} model",kind.to_ascii_lowercase()),&columns);
    for (i, g) in model.gaussians.iter().enumerate() {
        let mut row = vec![i.to_string()];
        row.extend(g.mu.iter().copied().map(formatModelValue));
        table.addRow(row);
    }
    table
}
fn makeCovariancesTable(model: &Model, keys: &[String], kind: &str) -> Table {
    let mut columns = vec![("Gaussian", "%s"), ("Annotation", "%s")];
    columns.extend(keys.iter().map(|k| (k.as_str(), FORMAT)));
    let mut table=Table::new(&format!("{kind}ModelCovariances"),&format!("Matrix to describe the (normalized) covariance for each Gaussian in the {} model; covariance matrices are joined by row",kind.to_ascii_lowercase()),&columns);
    for (i, g) in model.gaussians.iter().enumerate() {
        for (j, key) in keys.iter().enumerate() {
            let mut row = vec![i.to_string(), key.clone()];
            row.extend(g.sigma[j].iter().copied().map(formatModelValue));
            table.addRow(row);
        }
    }
    table
}
fn writeModelReport(data: &VariantDataManager, good: &Model, bad: Option<&Model>) -> GATKReport {
    let keys = &data.annotationKeys;
    let mut tables = vec![
        makeVectorTable(
            "AnnotationMeans",
            "Mean for each annotation, used to normalize data",
            "Annotation",
            "Mean",
            keys.iter().cloned(),
            data.meanVector.iter().copied(),
        ),
        makeVectorTable(
            "AnnotationStdevs",
            "Standard deviation for each annotation, used to normalize data",
            "Annotation",
            "StandardDeviation",
            keys.iter().cloned(),
            data.varianceVector.iter().copied(),
        ),
    ];
    for (name, polarity, model) in [
        ("GoodGaussianPMix", "Positive", Some(good)),
        ("BadGaussianPMix", "Negative", bad),
    ] {
        if let Some(model) = model {
            tables.push(makeVectorTable(
                name,
                "Pmixture log 10 used to evaluate model",
                "Gaussian",
                "pMixLog10",
                (0..model.gaussians.len()).map(|i| i.to_string()),
                model.gaussians.iter().map(|g| g.pMixtureLog10),
            ));
            tables.push(makeMeansTable(model, keys, polarity));
            tables.push(makeCovariancesTable(model, keys, polarity));
        }
    }
    GATKReport::fromTables(tables)
}

pub(super) fn saveModelReport(
    path: &str,
    data: &VariantDataManager,
    good: &Model,
    bad: Option<&Model>,
) -> HtsResult<()> {
    let report = writeModelReport(data, good, bad);
    let output = HtsPath::new(path).map_err(user)?;
    let path = output.toPath().map_err(user)?;
    let mut out = BufWriter::new(File::create(path).map_err(|e| {
        user(format!(
            "Couldn't write file {}. Exception writing to report output. {e}",
            path.display()
        ))
    })?);
    report
        .print(&mut out)
        .and_then(|_| out.flush())
        .map_err(|e| {
            user(format!(
                "Couldn't write file {}. Exception writing to report output. {e}",
                path.display()
            ))
        })
}

pub(super) struct InputModel {
    pub order: Vec<usize>,
    report: GATKReport,
}
fn number(raw: &str) -> HtsResult<f64> {
    double::parseDouble(&JStr::from(raw)).map_err(|_| {
        exception(
            "java.lang.NumberFormatException",
            format!("For input string: \"{raw}\""),
        )
    })
}
impl InputModel {
    pub fn load(path: &str, data: &mut VariantDataManager) -> HtsResult<Self> {
        let input = HtsPath::new(path).map_err(user)?;
        let bytes = std::fs::read(input.toPath().map_err(user)?)
            .map_err(|e| user(format!("Couldn't read file File: ({path}). Error was: {e}")))?;
        let report = GATKReport::loadReport(&bytes)?;
        for name in [
            "NegativeModelCovariances",
            "NegativeModelMeans",
            "BadGaussianPMix",
            "PositiveModelCovariances",
            "PositiveModelMeans",
            "GoodGaussianPMix",
            "AnnotationMeans",
            "AnnotationStdevs",
        ] {
            report.getTable(name)?;
        }
        let means = report.getTable("AnnotationMeans")?;
        let order = Self::orderAndValidateAnnotations(means, &data.annotationKeys)?;
        for (table, column, to) in [
            (means, "Mean", &mut data.meanVector),
            (
                report.getTable("AnnotationStdevs")?,
                "StandardDeviation",
                &mut data.varianceVector,
            ),
        ] {
            let mut found = vec![false; to.len()];
            for row in table.rows() {
                let key = row.get("Annotation")?;
                if let Some(i) = data.annotationKeys.iter().position(|name| name == key) {
                    to[i] = number(row.get(column)?)?;
                    found[i] = true;
                }
            }
            if found.contains(&false) {
                return Err(user("Incomplete normalization data in VQSR model."));
            }
        }
        Ok(Self { order, report })
    }

    fn orderAndValidateAnnotations(table: &Table, keys: &[String]) -> HtsResult<Vec<usize>> {
        let mut order = Vec::with_capacity(keys.len());
        for row in table.rows() {
            let key = row.get("Annotation")?;
            if let Some(i) = keys.iter().position(|s| s == key) {
                order.push(i);
            }
        }
        if order.len() != keys.len() || order.len() != table.rows().count() {
            return Err(Failure(1,"Annotations specified on the command line do not match annotations in the model report.".into()));
        }
        Ok(order)
    }

    pub fn GMMFromTables(&self, positive: bool) -> HtsResult<Model> {
        let (means, cov, mix) = if positive {
            (
                "PositiveModelMeans",
                "PositiveModelCovariances",
                "GoodGaussianPMix",
            )
        } else {
            (
                "NegativeModelMeans",
                "NegativeModelCovariances",
                "BadGaussianPMix",
            )
        };
        let means = self.report.getTable(means)?;
        let cov = self.report.getTable(cov)?;
        let mix = self.report.getTable(mix)?;
        let n = self.order.len();
        let k = means.rows().count();
        if k == 0 || n == 0 || mix.rows().count() != k || cov.rows().count() != n.saturating_mul(k)
        {
            return Err(user("Incorrect dimensions in Gaussian mixture model."));
        }
        let mut model = Model::new(k, 0, n);
        for (g, row) in model.gaussians.iter_mut().zip(means.rows()) {
            for (i, name) in means
                .getColumnInfo()
                .iter()
                .filter(|s| *s != "Gaussian")
                .enumerate()
            {
                let x =
                    g.mu.get_mut(i)
                        .ok_or_else(|| user("Too many mean columns in Gaussian mixture model."))?;
                *x = number(row.get(name)?)?;
            }
        }
        for (g, row) in model.gaussians.iter_mut().zip(mix.rows()) {
            g.pMixtureLog10 = number(row.get("pMixLog10")?)?;
        }
        for (r, row) in cov.rows().enumerate() {
            let g = &mut model.gaussians[r / n];
            for (i, name) in cov
                .getColumnInfo()
                .iter()
                .filter(|s| *s != "Gaussian" && *s != "Annotation")
                .enumerate()
            {
                let x = g.sigma[r % n].get_mut(i).ok_or_else(|| {
                    user("Too many covariance columns in Gaussian mixture model.")
                })?;
                *x = number(row.get(name)?)?;
            }
        }
        Ok(model)
    }
}
