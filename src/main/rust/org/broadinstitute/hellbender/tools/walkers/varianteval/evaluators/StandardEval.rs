//! Fixed class set selected by StandardEval.class.isAssignableFrom.
use super::evaluator::Module;

pub(super) const MEMBERS: [Module; 8] = [
    Module::CompOverlap,
    Module::CountVariants,
    Module::IndelLengthHistogram,
    Module::IndelSummary,
    Module::MultiallelicSummary,
    Module::TiTvVariantEvaluator,
    Module::ValidationReport,
    Module::VariantSummary,
];
