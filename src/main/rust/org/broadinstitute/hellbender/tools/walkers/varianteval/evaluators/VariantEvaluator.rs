//! VariantEval's standard evaluators and explicitly selected modules.
use super::*;
#[derive(Clone, Copy, PartialEq, Eq, PartialOrd, Ord)]
pub(super) enum Module {
    CompOverlap,
    CountVariants,
    GenotypeFilterSummary,
    IndelLengthHistogram,
    IndelSummary,
    MendelianViolationEvaluator,
    MetricsCollection,
    MultiallelicSummary,
    PrintMissingComp,
    ThetaVariantEvaluator,
    TiTvVariantEvaluator,
    ValidationReport,
    VariantAFEvaluator,
    VariantSummary,
}
const STANDARD: [Module; 8] = [
    Module::CompOverlap,
    Module::CountVariants,
    Module::IndelLengthHistogram,
    Module::IndelSummary,
    Module::MultiallelicSummary,
    Module::TiTvVariantEvaluator,
    Module::ValidationReport,
    Module::VariantSummary,
];
impl Module {
    pub fn name(self) -> &'static str {
        match self {
            Self::CompOverlap => "CompOverlap",
            Self::GenotypeFilterSummary => "GenotypeFilterSummary",
            Self::PrintMissingComp => "PrintMissingComp",
            Self::ThetaVariantEvaluator => "ThetaVariantEvaluator",
            Self::VariantAFEvaluator => "VariantAFEvaluator",
            Self::CountVariants => "CountVariants",
            Self::TiTvVariantEvaluator => "TiTvVariantEvaluator",
            Self::IndelLengthHistogram => "IndelLengthHistogram",
            Self::IndelSummary => "IndelSummary",
            Self::MendelianViolationEvaluator => "MendelianViolationEvaluator",
            Self::MetricsCollection => "MetricsCollection",
            Self::MultiallelicSummary => "MultiallelicSummary",
            Self::ValidationReport => "ValidationReport",
            Self::VariantSummary => "VariantSummary",
        }
    }
    pub(super) fn analysis(self) -> analysis::Analysis {
        match self {
            Self::CompOverlap => comp_overlap::ANALYSIS,
            Self::GenotypeFilterSummary => genotype_filter::ANALYSIS,
            Self::PrintMissingComp => missing_comp::ANALYSIS,
            Self::ThetaVariantEvaluator => theta::ANALYSIS,
            Self::VariantAFEvaluator => variant_af::ANALYSIS,
            Self::CountVariants => count::ANALYSIS,
            Self::TiTvVariantEvaluator => titv::ANALYSIS,
            Self::IndelLengthHistogram => histogram::ANALYSIS,
            Self::IndelSummary => indel::ANALYSIS,
            Self::MendelianViolationEvaluator => mendelian::ANALYSIS,
            Self::MetricsCollection => metrics::ANALYSIS,
            Self::MultiallelicSummary => multi::ANALYSIS,
            Self::ValidationReport => validation::ANALYSIS,
            Self::VariantSummary => summary::ANALYSIS,
        }
    }
}
pub(super) fn initializeEvaluationObjects(args: &ParsedArguments) -> HtsResult<Vec<Module>> {
    let mut modules = Vec::new();
    for name in args.values("eval-module") {
        if let Some(m) = STANDARD.iter().find(|m| m.name() == name) {
            modules.push(*m);
            continue;
        }
        modules.push(match name.as_str() {
            "MetricsCollection" => Module::MetricsCollection,
            "GenotypeFilterSummary" => Module::GenotypeFilterSummary,
            "PrintMissingComp" => Module::PrintMissingComp,
            "ThetaVariantEvaluator" => Module::ThetaVariantEvaluator,
            "VariantAFEvaluator" => Module::VariantAFEvaluator,
            "MendelianViolationEvaluator" => Module::MendelianViolationEvaluator,
            _ => return Err(arguments::missing(name)),
        });
    }
    if args.get("do-not-use-all-standard-modules") != Some("true") {
        modules.extend(STANDARD);
    }
    if [
        Module::CompOverlap,
        Module::CountVariants,
        Module::IndelSummary,
        Module::MultiallelicSummary,
        Module::TiTvVariantEvaluator,
    ]
    .iter()
    .all(|m| modules.contains(m))
    {
        modules.push(Module::MetricsCollection);
    }
    {
        for (kind, incompatible) in [
            ("AlleleCount", allele_count::getIncompatibleEvaluators()),
            ("Family", family::getIncompatibleEvaluators()),
            ("Sample", sample::getIncompatibleEvaluators()),
        ] {
            if incompatible.iter().any(|module| modules.contains(module))
                && args
                    .values("stratification-module")
                    .iter()
                    .any(|x| x == kind)
            {
                return Err(Failure(1,format!("Argument ST and ET has a bad value: The selected stratification {kind} and evaluator VariantSummary are incompatible due to combinatorial memory requirements. Please disable one")));
            }
        }
    }
    modules.sort();
    modules.dedup();
    Ok(modules)
}
pub(super) fn rate(n: i64, d: i64) -> f64 {
    n as f64 / d.max(1) as f64
}
pub(super) fn inverseRate(n: i64, d: i64) -> f64 {
    if n == 0 {
        0.0
    } else {
        (d / n.max(1)) as f64
    }
}
pub(super) fn ratio(n: i64, d: i64) -> f64 {
    rate(n, d)
}
pub(super) fn formattedPercent(n: i64, d: i64) -> String {
    if d == 0 {
        "NA".into()
    } else {
        crate::annotation_utils_native::formatTwoDecimals(100. * n as f64 / d as f64)
    }
}
pub(super) fn formattedRatio(n: i64, d: i64) -> String {
    if d == 0 {
        "NA".into()
    } else {
        crate::annotation_utils_native::formatTwoDecimals(n as f64 / d as f64)
    }
}
