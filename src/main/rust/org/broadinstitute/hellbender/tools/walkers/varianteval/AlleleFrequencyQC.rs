//! AlleleFrequencyQC's report and metric stages. The plotting backend is
//! separate from statistical evaluation and must not be silently skipped.
#![allow(non_snake_case)]
use super::*;
use crate::{
    allele_frequency_qc_metric::AlleleFrequencyQCMetric,
    copy_ratio_segment::doubleStreamSum,
    gatk_report::GATKReport,
    gatk_report_data_type::Value,
    metrics_utils::saveMetrics,
    queryname_sam::exception,
    r_script_executor::RScriptExecutor,
    train_variant_annotations_model::TemporaryFiles,
};
use commons_math::special::chi_square_cdf_35;
use ruhtsjdk::htsjdk::{
    samtools::metrics::MetricsFile,
    variant::vcf::{VCFHeader, VCFUtils},
};
use rupicard_jdk::java::{
    lang::{double, j_str::JStr},
    util::hash_map::StringValueMap,
};
use std::path::PathBuf;

const R_SCRIPT: &[u8] = include_bytes!(concat!(
    env!("CARGO_MANIFEST_DIR"),
    "/src/main/resources/org/broadinstitute/hellbender/tools/walkers/varianteval/plotAlleleFrequencyQC.R"
));

const FIELDS: &[Spec<'static>] = &[
    Spec::new("threshold", "pvalue-threshold", false, false),
    Spec::new("allowedVariance", "allowed-variance", false, false),
    Spec::new("debugFile", "debug-file", false, false),
];

pub(super) struct AlleleFrequencyQC {
    threshold: f64,
    allowedVariance: f64,
    pub(super) outFile: PathBuf,
    sample: String,
    tmp: Option<PathBuf>,
    _temporary: Option<TemporaryFiles>,
}

impl AlleleFrequencyQC {
    fn new(args: &ParsedArguments, tmp: Option<&Path>) -> HtsResult<Self> {
        let number = |key: &str, default: f64| -> HtsResult<f64> {
            let Some(raw) = args.get(key) else { return Ok(default) };
            double::parseDouble(&JStr::from(raw)).map_err(|_| Failure(1, format!(
                "Argument {key} has a bad value: {raw}. Failure constructing 'Double' from the string '{raw}'."
            )))
        };
        let threshold = number("threshold", 0.05)?;
        let allowedVariance = number("allowedVariance", 0.01)?;
        let (outFile, temporary) = if let Some(f) = args.get("debugFile") {
            (PathBuf::from(f), None)
        } else {
            let mut files = TemporaryFiles::create(tmp)?;
            (files.path("variant_eval", ".txt"), Some(files))
        };
        Ok(Self {
            threshold,
            allowedVariance,
            outFile,
            sample: String::new(),
            tmp: tmp.map(Path::to_owned),
            _temporary: temporary,
        })
    }

    pub(super) fn onTraversalStart(&mut self, readers: &[VCFFileReader]) -> HtsResult<()> {
        RScriptExecutor::checkIfRunningInGatkLiteDocker()?;
        let merged;
        let header = if readers.len() == 1 {
            readers[0].getFileHeader()
        } else {
            let mut headers: Vec<_> = readers.iter().map(|r| r.getFileHeader().clone()).collect();
            merged = VCFHeader::fromMetaData(
                VCFUtils::smartMergeHeaders(&mut headers, true)
                    .map_err(|e| exception(e.className(), e))?,
            );
            &merged
        };
        self.sample = header.getOtherHeaderLine("sampleAlias")
            .ok_or_else(|| exception("java.lang.NullPointerException", concat!(
                "Cannot invoke \"htsjdk.variant.vcf.VCFHeaderLine.getValue()\" because the return value of ",
                "\"htsjdk.variant.vcf.VCFHeader.getOtherHeaderLine(String)\" is null"
            )))?
            .getValue().unwrap_or_default().to_owned();
        Ok(())
    }

    pub(super) fn variantEvalArgs() -> (
        Vec<strat::Stratifier>, Vec<evaluator::Module>, arguments::StratifyingScale,
    ) {
        let mut strata = required_stratification::MEMBERS.to_vec();
        strata.extend([strat::Stratifier::AlleleFrequency, strat::Stratifier::Filter]);
        strata.sort();
        (
            strata,
            vec![evaluator::Module::VariantAFEvaluator],
            arguments::StratifyingScale::Logarithmic,
        )
    }

    fn calculateChiSquaredStatistic(afMap: &StringValueMap<Vec<f64>>, variance: f64) -> f64 {
        let sum = doubleStreamSum(afMap.values().map(|afs| match afs.as_slice() {
            [first, second, ..] => {
                let difference = *first - *second;
                difference * difference
            }
            _ => 0.0,
        }));
        sum / (variance * variance)
    }

    // Parse the serialized report, including the upstream %.8f rounding.
    // Collectors.groupingBy uses HashMap.computeIfAbsent. Its encounter
    // order matters both within a bin and for the final compensated sum.
    pub(crate) fn computeMetric(
        report: &[u8],
        sample: String,
        allowedVariance: f64,
    ) -> HtsResult<AlleleFrequencyQCMetric> {
        let report = GATKReport::loadReport(report)?;
        let table = report.getTable("VariantAFEvaluator")?;
        let mut afMap = StringValueMap::<Vec<f64>>::default();
        for row in table.rows() {
            if row.get("Filter")? != "called" {
                continue;
            }
            let bin = JStr::from(row.get("AlleleFrequency")?);
            let Value::Decimal(avg) = row.getObject("avgVarAF")? else {
                return Err(user("Expected decimal avgVarAF in VariantAFEvaluator"));
            };
            afMap.compute_if_absent(Some(bin), |_| Vec::new()).push(avg);
        }
        if afMap.len() <= 1 {
            return Err(user("Not enough allele frequency bins"));
        }
        let chiSqValue = Self::calculateChiSquaredStatistic(&afMap, allowedVariance);
        let pVal = 1.0 - chi_square_cdf_35(afMap.len() - 1, chiSqValue).map_err(|e| {
            let class = "org.apache.commons.math3.exception.ConvergenceException";
            if e == commons_math::error::MathError::NonFinite && chiSqValue.is_infinite() {
                exception(class, "illegal state: Continued fraction diverged to NaN for value ∞")
            } else {
                exception(class, e)
            }
        })?;
        Ok(AlleleFrequencyQCMetric {
            SAMPLE: sample,
            METRIC_TYPE: "Allele Frequency".into(),
            METRIC_VALUE: pVal,
            CHI_SQ_VALUE: chiSqValue,
        })
    }

    pub(super) fn onTraversalSuccess(self, metricOutput: &str) -> HtsResult<()> {
        let report = std::fs::read(&self.outFile).map_err(user)?;
        let metric = Self::computeMetric(&report, self.sample.clone(), self.allowedVariance)?;
        let pVal = metric.METRIC_VALUE;
        let mut metricsFile = MetricsFile::<i32>::new();
        metricsFile.addMetric(metric.into());
        let path = std::path::absolute(metricOutput).map_err(user)?;
        let absolute = |p: &Path| -> HtsResult<String> {
            std::path::absolute(p).map_err(user)?
                .into_os_string().into_string().map_err(|_| user("Invalid local report path"))
        };
        let output = path.to_str().ok_or("Invalid metrics output path")?;
        saveMetrics(&metricsFile, output)?;
        let mut executor = RScriptExecutor::new();
        executor.addScript("plotAlleleFrequencyQC.R", R_SCRIPT);
        executor.addArgs([absolute(&self.outFile)?, output.to_owned(), self.sample]);
        executor.exec(self.tmp.as_deref()).map_err(RScriptExecutor::messageOnly)?;
        if pVal < self.threshold {
            eprintln!("ERROR AlleleFrequencyQC - Allele frequencies between your array VCF and the expected VCF do not match with a significant pvalue of {}", double::toString(pVal));
        }
        Ok(())
    }
}

pub(crate) fn run_os(argv: &[OsString]) -> ExitCode {
    let mut fields = arguments::FIELDS.to_vec();
    fields.extend_from_slice(FIELDS);
    run_cli_with_temp(argv, &fields, crate::gkl_bgzf::Level::Launcher, |args, tmp| {
        traverse(args, Some(AlleleFrequencyQC::new(args, tmp)?))
    })
}
