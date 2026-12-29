//! DefaultMultiVariantInputArgumentCollection supplies paths, not tagged
//! FeatureInputs. A separate data source is created for every occurrence.
#![allow(non_snake_case)]
use crate::failure::HtsResult;
use ruhtsjdk::htsjdk::io::HtsPath;
use rupicard_barclay::argparser::command_line_argument_parser::{ArgumentSpec, ParsedArguments};
pub(crate) const VARIANT: ArgumentSpec<'static> = ArgumentSpec::new("variant", "V", false, true)
    .required()
    .taggable();
pub(crate) fn getDrivingVariantPaths<'a>(args: &'a ParsedArguments<'_>) -> &'a [String] {
    args.values("variant")
}

// Bind the argument list before any file is opened. The original paths and
// parsed providers have identical ordering, including expanded list entries.
pub(crate) struct DrivingVariantPaths<'a> {
    pub(crate) raw: &'a [String],
    pub(crate) sources: Vec<HtsPath>,
}

impl<'a> DrivingVariantPaths<'a> {
    pub(crate) fn bind(args: &'a ParsedArguments<'_>) -> HtsResult<Self> {
        let raw = getDrivingVariantPaths(args);
        let sources = raw.iter().map(|path| {
            HtsPath::new(path).map_err(|_| crate::gatk_path::argumentFailure("variant", path))
        }).collect::<HtsResult<Vec<_>>>()?;
        Ok(Self { raw, sources })
    }
}
