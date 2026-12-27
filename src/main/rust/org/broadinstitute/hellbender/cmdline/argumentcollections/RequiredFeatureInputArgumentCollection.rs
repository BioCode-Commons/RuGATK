//! RequiredFeatureInputArgumentCollection.java
//! One or more FeatureInput<Feature> records, in argument order.
#![allow(non_snake_case, non_upper_case_globals)]

use super::optional_feature_input_argument_collection::collectInputFiles;
use crate::joint_arguments::SourcePath;
use rupicard_barclay::argparser::command_line_argument_parser::{ArgumentSpec, ParsedArguments};

const serialVersionUID: i64 = 1;
pub const DOC: &str = "File containing features";
pub const ELEMENT_TYPE: &str = "FeatureInput<Feature>";
pub const ARGUMENT: ArgumentSpec<'static> = ArgumentSpec::new("feature", "F", false, true)
    .required()
    .taggable();

/// The field starts out null. Barclay initializes the list during binding.
pub struct RequiredFeatureInputArgumentCollection<T> {
    pub featureFiles: Option<Vec<T>>,
}

impl<T> Default for RequiredFeatureInputArgumentCollection<T> {
    fn default() -> Self {
        Self { featureFiles: None }
    }
}

impl<'a> RequiredFeatureInputArgumentCollection<SourcePath<'a>> {
    pub fn new() -> Self {
        Self::default()
    }

    pub fn fromParsedArguments(args: &'a ParsedArguments<'_>) -> Self {
        Self::fromParsedArgumentsWith(args, |raw, tag| SourcePath { raw, tag })
    }
}

impl<T> RequiredFeatureInputArgumentCollection<T> {
    pub fn fromParsedArgumentsWith<'a>(
        args: &'a ParsedArguments<'_>,
        input: impl FnMut(&'a str, Option<&'a str>) -> T,
    ) -> Self {
        Self {
            featureFiles: Some(collectInputFiles(args, ARGUMENT.name, input)),
        }
    }
}
