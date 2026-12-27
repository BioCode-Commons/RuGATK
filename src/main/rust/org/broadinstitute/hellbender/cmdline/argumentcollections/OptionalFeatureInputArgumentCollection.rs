//! OptionalFeatureInputArgumentCollection.java
//! Zero or more FeatureInput<Feature> records, in argument order.
#![allow(non_snake_case, non_upper_case_globals)]

use crate::joint_arguments::SourcePath;
use rupicard_barclay::argparser::command_line_argument_parser::{ArgumentSpec, ParsedArguments};

const serialVersionUID: i64 = 1;
pub const DOC: &str = "File containing features";
pub const ELEMENT_TYPE: &str = "FeatureInput<Feature>";
pub const ARGUMENT: ArgumentSpec<'static> =
    ArgumentSpec::new("feature", "F", false, true).taggable();

/// The field starts out null. Barclay initializes the list during binding.
pub struct OptionalFeatureInputArgumentCollection<T> {
    pub featureFiles: Option<Vec<T>>,
}

impl<T> Default for OptionalFeatureInputArgumentCollection<T> {
    fn default() -> Self {
        Self { featureFiles: None }
    }
}

impl<'a> OptionalFeatureInputArgumentCollection<SourcePath<'a>> {
    pub fn new() -> Self {
        Self::default()
    }

    pub fn fromParsedArguments(args: &'a ParsedArguments<'_>) -> Self {
        Self::fromParsedArgumentsWith(args, |raw, tag| SourcePath { raw, tag })
    }
}

impl<T> OptionalFeatureInputArgumentCollection<T> {
    pub fn fromParsedArgumentsWith<'a>(
        args: &'a ParsedArguments<'_>,
        input: impl FnMut(&'a str, Option<&'a str>) -> T,
    ) -> Self {
        Self {
            featureFiles: Some(collectInputFiles(args, ARGUMENT.name, input)),
        }
    }
}

/// The caller supplies the engine's FeatureInput constructor. Barclay has
/// already validated tags, expanded lists and enforced required arguments.
/// Pass each tag intact, including its attributes and any tagged "null" path.
pub(super) fn collectInputFiles<'a, T>(
    args: &'a ParsedArguments<'_>,
    name: &str,
    mut input: impl FnMut(&'a str, Option<&'a str>) -> T,
) -> Vec<T> {
    args.values(name)
        .iter()
        .zip(args.tags(name))
        .map(|(path, tag)| input(path.as_str(), tag.as_deref()))
        .collect()
}
