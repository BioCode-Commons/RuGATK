//! Optional alignment inputs. Preserve the original order and tags while
//! exposing an immutable view over Barclay's parsed collection.
#![allow(non_snake_case)]

use crate::joint_arguments::SourcePath;
use rupicard_barclay::argparser::command_line_argument_parser::{ArgumentSpec, ParsedArguments};

pub(crate) const INPUT: ArgumentSpec<'static> =
    ArgumentSpec::new("input", "I", false, true).taggable();

pub(crate) struct OptionalReadInputArgumentCollection<'a> {
    readInputNames: &'a [String],
    tags: &'a [Option<String>],
}

impl<'a> OptionalReadInputArgumentCollection<'a> {
    pub(crate) fn new(args: &'a ParsedArguments<'_>) -> Self {
        Self {
            readInputNames: args.values("input"),
            tags: args.tags("input"),
        }
    }

    pub(crate) fn getReadPathSpecifiers(self) -> impl ExactSizeIterator<Item = SourcePath<'a>> + 'a {
        self.readInputNames
            .iter()
            .zip(self.tags)
            .map(|(raw, tag)| SourcePath { raw, tag: tag.as_deref() })
    }
}
