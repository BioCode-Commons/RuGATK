//! Required config file plus all inherited track arguments.
use crate::sv_stratification_arguments::{CONFIG, OPTIONS};
use rupicard_barclay::argparser::command_line_argument_parser::ArgumentSpec as Spec;
pub(crate) fn arguments() -> Vec<Spec<'static>> {
    let mut args = vec![Spec::new(CONFIG, "", false, false).required().taggable()];
    args.extend_from_slice(OPTIONS);
    args
}
