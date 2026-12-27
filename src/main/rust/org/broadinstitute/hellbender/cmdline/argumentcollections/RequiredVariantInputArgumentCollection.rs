//! RequiredVariantInputArgumentCollection.java
//! One or more FeatureInput<VariantContext> records, in argument order.
#![allow(non_snake_case, non_upper_case_globals)]

use super::optional_feature_input_argument_collection::collectInputFiles;
use crate::joint_arguments::SourcePath;
use rupicard_barclay::argparser::command_line_argument_parser::{ArgumentSpec, ParsedArguments};

const serialVersionUID: i64 = 1;
pub const DOC: &str = "One or more files containing variants";
pub const ELEMENT_TYPE: &str = "FeatureInput<VariantContext>";
pub const ARGUMENT: ArgumentSpec<'static> = ArgumentSpec::new("variant", "V", false, true)
    .required()
    .taggable();

/// The field starts out null. Barclay initializes the list during binding.
pub struct RequiredVariantInputArgumentCollection<T> {
    pub variantFiles: Option<Vec<T>>,
}

impl<T> Default for RequiredVariantInputArgumentCollection<T> {
    fn default() -> Self {
        Self { variantFiles: None }
    }
}

impl<'a> RequiredVariantInputArgumentCollection<SourcePath<'a>> {
    pub fn new() -> Self {
        Self::default()
    }

    pub fn fromParsedArguments(args: &'a ParsedArguments<'_>) -> Self {
        Self::fromParsedArgumentsWith(args, |raw, tag| SourcePath { raw, tag })
    }
}

impl<T> RequiredVariantInputArgumentCollection<T> {
    pub fn fromParsedArgumentsWith<'a>(
        args: &'a ParsedArguments<'_>,
        input: impl FnMut(&'a str, Option<&'a str>) -> T,
    ) -> Self {
        Self {
            variantFiles: Some(collectInputFiles(args, ARGUMENT.name, input)),
        }
    }
}
