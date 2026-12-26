//! DefaultMultiVariantInputArgumentCollection supplies paths, not tagged
//! FeatureInputs. A separate data source is created for every occurrence.
#![allow(non_snake_case)]
use rupicard_barclay::argparser::command_line_argument_parser::{ArgumentSpec, ParsedArguments};
pub(crate) const VARIANT: ArgumentSpec<'static> = ArgumentSpec::new("variant", "V", false, true)
    .required()
    .taggable();
pub(crate) fn getDrivingVariantPaths<'a>(args: &'a ParsedArguments<'_>) -> &'a [String] {
    args.values("variant")
}
