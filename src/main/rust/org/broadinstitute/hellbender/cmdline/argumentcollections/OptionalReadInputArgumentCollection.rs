//! Optional inputs after Barclay argument and list expansion.
#![allow(non_snake_case)]

use crate::{
    failure::HtsResult,
    joint_arguments::SourcePath,
    read_input_argument_collection::{BoundReadPaths, ReadInputArgumentCollection, ReadInputArguments},
};
use ruhtsjdk::htsjdk::io::{HtsPath, IOPath};
use rupicard_barclay::argparser::command_line_argument_parser::{ArgumentSpec, ParsedArguments};
use std::path::PathBuf;

pub const INPUT: ArgumentSpec<'static> =
    ArgumentSpec::new("input", "I", false, true).taggable();
pub const READ_INDEX: ArgumentSpec<'static> =
    crate::read_input_argument_collection::READ_INDEX.taggable();
pub use crate::read_input_argument_collection::READ_VALIDATION_STRINGENCY;

/// The joint command parser must be able to inspect the original spellings
/// and tags before URI validation. Keep that operation lazy and infallible.
#[derive(Clone, Copy)]
pub(crate) struct BorrowedReadInputs<'a> {
    readInputNames: &'a [String],
    tags: &'a [Option<String>],
}

impl<'a> BorrowedReadInputs<'a> {
    pub(crate) fn new(args: &'a ParsedArguments<'_>) -> Self {
        Self {
            readInputNames: args.values(INPUT.name),
            tags: args.tags(INPUT.name),
        }
    }

    pub(crate) fn getReadPathSpecifiers(self) -> impl ExactSizeIterator<Item = SourcePath<'a>> + 'a {
        self.readInputNames
            .iter()
            .zip(self.tags)
            .map(|(raw, tag)| SourcePath { raw, tag: tag.as_deref() })
    }
}

/// A bound collection accepts zero or more paths. The shared binder
/// constructs the URI objects, including values preceding a collection
/// clear. Provider resolution and index-count checks belong to later stages.
pub struct OptionalReadInputArgumentCollection<'a> {
    inputs: BorrowedReadInputs<'a>,
    common: ReadInputArguments<'a>,
    bound: BoundReadPaths<'a>,
}

impl<'a> OptionalReadInputArgumentCollection<'a> {
    pub fn new(args: &'a ParsedArguments<'_>) -> HtsResult<Self> {
        let sources = BoundReadPaths::bindOptionalInputs(args)?;
        let common = ReadInputArguments::new(args)?;
        let bound = BoundReadPaths::bindRemaining(args, sources)?;
        Ok(Self { inputs: BorrowedReadInputs::new(args), common, bound })
    }

    /// Transfer the constructed paths in argument order without cloning them.
    pub fn intoSources(self) -> Vec<HtsPath> {
        self.bound.sources
    }
}

fn toPath(path: &HtsPath) -> HtsResult<PathBuf> {
    path.toPath().map(PathBuf::from).map_err(crate::gatk_path::inputPathFailure)
}

impl ReadInputArgumentCollection for OptionalReadInputArgumentCollection<'_> {
    fn arguments(&self) -> &ReadInputArguments<'_> {
        &self.common
    }

    fn getReadPathSpecifiers(&self) -> impl ExactSizeIterator<Item = SourcePath<'_>> {
        self.inputs.getReadPathSpecifiers()
    }

    fn getReadPaths(&self) -> HtsResult<Vec<PathBuf>> {
        self.bound.sources.iter().map(toPath).collect()
    }

    fn getReadIndexPaths(&self) -> Option<impl ExactSizeIterator<Item = HtsResult<PathBuf>> + '_> {
        let indices = &self.bound.index_sources;
        (!indices.is_empty()).then(|| indices.iter().map(toPath))
    }
}
