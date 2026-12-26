//! The optional configuration uses the same thresholds as SVStratify.
use crate::sv_stratification_arguments::{CONFIG, OPTIONS};
use rupicard_barclay::argparser::command_line_argument_parser::ArgumentSpec as Spec;
pub(crate) fn options() -> impl Iterator<Item = Spec<'static>> {
    std::iter::once(Spec::new(CONFIG, "", false, false).taggable()).chain(OPTIONS.iter().copied())
}
