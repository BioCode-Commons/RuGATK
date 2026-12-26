//! Report parameters relevant to BQSR base substitution covariates.
#![allow(non_snake_case)]
use crate::{failure::HtsResult, gatk_report_table::GATKReportTable, variant_walker::native::user};
use rupicard_barclay::argparser::command_line_argument_parser::{
    ArgumentSpec as Spec, ParsedArguments,
};
use rupicard_jdk::java::lang::{integer::parseInt, j_str::JStr};
pub(crate) const ARGUMENTS: [Spec<'static>; 17] = [
    Spec::new("mismatches-context-size", "mcs", false, false),
    Spec::new("indels-context-size", "ics", false, false),
    Spec::new("maximum-cycle-value", "max-cycle", false, false),
    Spec::new("mismatches-default-quality", "", false, false),
    Spec::new("insertions-default-quality", "", false, false),
    Spec::new("deletions-default-quality", "", false, false),
    Spec::new("low-quality-tail", "", false, false),
    Spec::new("quantizing-levels", "", false, false),
    Spec::new("binary-tag-name", "", false, false),
    Spec::new("bqsr-baq-gap-open-penalty", "", false, false),
    Spec::new("preserve-qscores-less-than", "", false, false),
    Spec::new("enable-baq", "", true, false),
    Spec::new("compute-indel-bqsr-tables", "indels", true, false),
    Spec::new("use-original-qualities", "OQ", true, false),
    Spec::new("default-base-qualities", "", false, false),
    Spec::new("default-platform", "", false, false),
    Spec::new("force-platform", "", false, false),
];
pub(crate) struct RecalibrationArgumentCollection {
    pub(crate) MISMATCHES_CONTEXT_SIZE: i32,
    pub(crate) INDELS_CONTEXT_SIZE: i32,
    pub(crate) MAXIMUM_CYCLE_VALUE: i32,
    pub(crate) LOW_QUAL_TAIL: i8,
    pub(crate) PRESERVE_QSCORES_LESS_THAN: i32,
    pub(crate) QUANTIZING_LEVELS: i32,
    pub(crate) computeIndelBQSRTables: bool,
    pub(crate) enableBAQ: bool,
    pub(crate) BAQGOP: f64,
    pub(crate) useOriginalBaseQualities: bool,
    pub(crate) defaultBaseQualities: i8,
    pub(crate) DEFAULT_PLATFORM: Option<String>,
    pub(crate) FORCE_PLATFORM: Option<String>,
    MISMATCHES_DEFAULT_QUALITY: i8,
    INSERTIONS_DEFAULT_QUALITY: i8,
    DELETIONS_DEFAULT_QUALITY: i8,
    BINARY_TAG_NAME: Option<String>,
}
impl Default for RecalibrationArgumentCollection {
    fn default() -> Self {
        Self {
            MISMATCHES_CONTEXT_SIZE: 2,
            INDELS_CONTEXT_SIZE: 3,
            MAXIMUM_CYCLE_VALUE: 500,
            LOW_QUAL_TAIL: 2,
            PRESERVE_QSCORES_LESS_THAN: 6,
            QUANTIZING_LEVELS: 16,
            computeIndelBQSRTables: false,
            enableBAQ: false,
            BAQGOP: crate::baq::DEFAULT_GOP,
            useOriginalBaseQualities: false,
            defaultBaseQualities: -1,
            DEFAULT_PLATFORM: None,
            FORCE_PLATFORM: None,
            MISMATCHES_DEFAULT_QUALITY: -1,
            INSERTIONS_DEFAULT_QUALITY: 45,
            DELETIONS_DEFAULT_QUALITY: 45,
            BINARY_TAG_NAME: None,
        }
    }
}
impl RecalibrationArgumentCollection {
    // AnalyzeCovariates compares the decoded report arguments, not the CLI
    // strings. Keep the original ordering and the omission of indels_context_size.
    pub(crate) fn compareReportArguments(
        &self,
        other: &Self,
        thisRole: &str,
        otherRole: &str,
    ) -> Vec<String> {
        let mut differences = Vec::new();
        let mut compareSimpleReportArgument =
            |label: &str, a: Option<String>, b: Option<String>| {
                if a != b {
                    differences.push(format!("{label}: differences between '{thisRole}' {{{}}} and '{otherRole}' {{{}}}.",
                     a.unwrap_or_default(), b.unwrap_or_default()));
                }
            };
        macro_rules! number {
            ($name:literal,$field:ident) => {
                compareSimpleReportArgument(
                    $name,
                    Some(self.$field.to_string()),
                    Some(other.$field.to_string()),
                )
            };
        }
        number!("Mismatches_context_size", MISMATCHES_CONTEXT_SIZE);
        number!("Mismatches_default_quality", MISMATCHES_DEFAULT_QUALITY);
        number!("Deletions_default_quality", DELETIONS_DEFAULT_QUALITY);
        number!("Insertions_default_quality", INSERTIONS_DEFAULT_QUALITY);
        number!("Maximum_cycle_value", MAXIMUM_CYCLE_VALUE);
        number!("Low_quality_tail", LOW_QUAL_TAIL);
        compareSimpleReportArgument(
            "Default_platform",
            self.DEFAULT_PLATFORM.clone(),
            other.DEFAULT_PLATFORM.clone(),
        );
        compareSimpleReportArgument(
            "Force_platform",
            self.FORCE_PLATFORM.clone(),
            other.FORCE_PLATFORM.clone(),
        );
        number!("Quantizing_levels", QUANTIZING_LEVELS);
        compareSimpleReportArgument(
            "Binary_tag_name",
            self.BINARY_TAG_NAME.clone(),
            other.BINARY_TAG_NAME.clone(),
        );
        differences
    }

    // The application path only needs the core covariate fields. Decode the
    // additional values used to compare reports here without changing its policy.
    pub(crate) fn initializeComparisonArguments(table: &GATKReportTable) -> HtsResult<Self> {
        let mut rac = Self::initializeArgumentCollectionTable(table)?;
        for row in table.rows() {
            let name = row.get("Argument")?;
            let value = row.get("Value")?;
            let number = || {
                parseInt(&JStr::from(value)).map_err(|_| user(format!("Invalid {name}: {value}")))
            };
            let byte = || {
                number()?
                    .try_into()
                    .map_err(|_| user(format!("Invalid {name}: {value}")))
            };
            let text = || (value != "null").then(|| value.to_owned());
            match name {
                "mismatches_default_quality" => rac.MISMATCHES_DEFAULT_QUALITY = byte()?,
                "deletions_default_quality" => rac.DELETIONS_DEFAULT_QUALITY = byte()?,
                "insertions_default_quality" => rac.INSERTIONS_DEFAULT_QUALITY = byte()?,
                "default_platform" => rac.DEFAULT_PLATFORM = text(),
                "force_platform" => rac.FORCE_PLATFORM = text(),
                "quantizing_levels" => rac.QUANTIZING_LEVELS = number()?,
                "binary_tag_name" => rac.BINARY_TAG_NAME = text(),
                _ => (),
            }
        }
        Ok(rac)
    }

    pub(crate) fn new(args: &ParsedArguments) -> HtsResult<Self> {
        use crate::failure::Failure;
        let number = |name: &str, default: i32| -> HtsResult<i32> {
            args.get(name)
                .map(|v| crate::apply_bqsr_unique_arguments::integer(name, v))
                .unwrap_or(Ok(default))
        };
        let byte = |name: &str, default: i8| -> HtsResult<i8> {
            let Some(value) = args.get(name) else {
                return Ok(default);
            };
            parseInt(&JStr::from(value)).ok().and_then(|v|v.try_into().ok()).ok_or_else(||Failure(1,format!("Argument {name} has a bad value: {value}. Failure constructing 'Byte' from the string '{value}'.")))
        };
        let mut rac = Self::default();
        if let Some(raw) = args.get("bqsr-baq-gap-open-penalty") {
            rac.BAQGOP = rupicard_jdk::java::lang::double::parseDouble(&JStr::from(raw)).map_err(|_|Failure(1,format!("Argument bqsr-baq-gap-open-penalty has a bad value: {raw}. Failure constructing 'Double' from the string '{raw}'.")))?;
        }
        rac.enableBAQ = args.get("enable-baq") == Some("true");
        rac.MISMATCHES_CONTEXT_SIZE =
            number("mismatches-context-size", rac.MISMATCHES_CONTEXT_SIZE)?;
        rac.INDELS_CONTEXT_SIZE = number("indels-context-size", rac.INDELS_CONTEXT_SIZE)?;
        rac.MAXIMUM_CYCLE_VALUE = number("maximum-cycle-value", rac.MAXIMUM_CYCLE_VALUE)?;
        rac.LOW_QUAL_TAIL = byte("low-quality-tail", rac.LOW_QUAL_TAIL)?;
        rac.PRESERVE_QSCORES_LESS_THAN =
            number("preserve-qscores-less-than", rac.PRESERVE_QSCORES_LESS_THAN)?;
        rac.QUANTIZING_LEVELS = number("quantizing-levels", rac.QUANTIZING_LEVELS)?;
        rac.computeIndelBQSRTables = args.get("compute-indel-bqsr-tables") == Some("true");
        rac.useOriginalBaseQualities = args.get("use-original-qualities") == Some("true");
        rac.defaultBaseQualities = byte("default-base-qualities", rac.defaultBaseQualities)?;
        rac.DEFAULT_PLATFORM = args.get("default-platform").map(str::to_owned);
        rac.FORCE_PLATFORM = args.get("force-platform").map(str::to_owned);
        rac.MISMATCHES_DEFAULT_QUALITY =
            byte("mismatches-default-quality", rac.MISMATCHES_DEFAULT_QUALITY)?;
        rac.INSERTIONS_DEFAULT_QUALITY =
            byte("insertions-default-quality", rac.INSERTIONS_DEFAULT_QUALITY)?;
        rac.DELETIONS_DEFAULT_QUALITY =
            byte("deletions-default-quality", rac.DELETIONS_DEFAULT_QUALITY)?;
        rac.BINARY_TAG_NAME = args.get("binary-tag-name").map(str::to_owned);
        Ok(rac)
    }
    pub(crate) fn generateReportTable(&self) -> GATKReportTable {
        let mut args = GATKReportTable::new(
            "Arguments",
            "Recalibration argument collection values used in this run",
            &[("Argument", "%s"), ("Value", "%s")],
        );
        let optional = |value: &Option<String>| value.as_deref().unwrap_or("null").to_owned();
        for (name, value) in [
            ("binary_tag_name", optional(&self.BINARY_TAG_NAME)),
            (
                "covariate",
                "ReadGroupCovariate,QualityScoreCovariate,ContextCovariate,CycleCovariate".into(),
            ),
            ("default_platform", optional(&self.DEFAULT_PLATFORM)),
            (
                "deletions_default_quality",
                self.DELETIONS_DEFAULT_QUALITY.to_string(),
            ),
            ("force_platform", optional(&self.FORCE_PLATFORM)),
            ("indels_context_size", self.INDELS_CONTEXT_SIZE.to_string()),
            (
                "insertions_default_quality",
                self.INSERTIONS_DEFAULT_QUALITY.to_string(),
            ),
            ("low_quality_tail", self.LOW_QUAL_TAIL.to_string()),
            ("maximum_cycle_value", self.MAXIMUM_CYCLE_VALUE.to_string()),
            (
                "mismatches_context_size",
                self.MISMATCHES_CONTEXT_SIZE.to_string(),
            ),
            (
                "mismatches_default_quality",
                self.MISMATCHES_DEFAULT_QUALITY.to_string(),
            ),
            ("no_standard_covs", "false".into()),
            ("quantizing_levels", self.QUANTIZING_LEVELS.to_string()),
            ("recalibration_report", "null".into()),
            ("run_without_dbsnp", "false".into()),
            ("solid_nocall_strategy", "THROW_EXCEPTION".into()),
            ("solid_recal_mode", "SET_Q_ZERO".into()),
        ] {
            args.addRow(vec![name.into(), value]);
        }
        args
    }
    pub(crate) fn quantizingLevels(table: &GATKReportTable) -> HtsResult<usize> {
        for row in table.rows() {
            if row.get("Argument")? == "quantizing_levels" {
                let value = row.get("Value")?;
                let n = parseInt(&JStr::from(value))
                    .map_err(|_| user(format!("Invalid quantizing_levels: {value}")))?;
                if n <= 0 {
                    return Err(user(format!("Invalid quantizing_levels: {value}")));
                }
                return Ok(n as usize);
            }
        }
        Ok(16)
    }
    pub(crate) fn initializeArgumentCollectionTable(table: &GATKReportTable) -> HtsResult<Self> {
        const COVS: &str =
            "ReadGroupCovariate,QualityScoreCovariate,ContextCovariate,CycleCovariate";
        let mut rac = Self::default();
        for row in table.rows() {
            let name = row.get("Argument")?;
            let value = row.get("Value")?;
            let number = || {
                parseInt(&JStr::from(value)).map_err(|_| user(format!("Invalid {name}: {value}")))
            };
            match name{
                "mismatches_context_size"=>rac.MISMATCHES_CONTEXT_SIZE=number()?,
                "indels_context_size"=>rac.INDELS_CONTEXT_SIZE=number()?,
                "maximum_cycle_value"=>rac.MAXIMUM_CYCLE_VALUE=number()?,
                "low_quality_tail"=>rac.LOW_QUAL_TAIL=number()?.try_into().map_err(|_|user("Invalid low_quality_tail."))?,
                "covariate" if value!="null"&&value!=COVS=>return Err(user(format!("Non-standard covariates are not supported. Only the following are supported [{}] but was [{}]",COVS.replace(',',", "),value.replace(',',", ")))),
                "no_standard_covs" if value.eq_ignore_ascii_case("true")=>return Err(user(format!("Non-standard covariates are not supported. Only the following are supported [{}] but no_standard_covs was true",COVS.replace(',',", ")))),
                "solid_recal_mode" if value!="SET_Q_ZERO"=>return Err(user("Solid is not supported. Only SET_Q_ZERO is allowed as value for solid_recal_mode")),
                "solid_nocall_strategy" if value!="THROW_EXCEPTION"=>return Err(user("Solid is not supported. Only THROW_EXCEPTION is allowed as value for solid_nocall_strategy")),
                _=>()
            }
        }
        Ok(rac)
    }
}
