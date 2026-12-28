//! Native view of the read inputs, indices and validation policy after
//! Barclay has expanded argument files and validated any tag attributes.
#![allow(non_snake_case, non_upper_case_globals)]

use crate::failure::{Failure, HtsResult};
use ruhtsjdk::htsjdk::{
    io::{HtsPath, IOPath},
    samtools::ValidationStringency,
};
use rupicard_barclay::argparser::command_line_argument_parser::{ArgumentSpec, ParsedArguments};
use std::{fmt, path::Path};

pub const readIndices: ArgumentSpec<'static> =
    ArgumentSpec::new("read-index", "read-index", false, true).taggable();
pub const readValidationStringency: ArgumentSpec<'static> =
    ArgumentSpec::new("read-validation-stringency", "VS", false, false);

/// The URI and the optional logical name have separate lifetimes. Retain
/// the validated tag text without copying or reparsing it during traversal.
pub struct ReadPathSpecifier<'a> {
    pub path: HtsPath,
    tag: Option<&'a str>,
}

impl<'a> ReadPathSpecifier<'a> {
    pub fn getTag(&self) -> Option<&'a str> {
        self.tag.and_then(|tag| tag.split(',').next())
    }

    /// Barclay assigns an empty map even for an untagged argument.
    pub fn getTagAttributes(&self) -> impl Iterator<Item = (&'a str, &'a str)> {
        self.tag.unwrap_or_default().split(',').skip(1).filter_map(|pair| pair.split_once('='))
    }
}

impl fmt::Display for ReadPathSpecifier<'_> {
    fn fmt(&self, out: &mut fmt::Formatter<'_>) -> fmt::Result {
        out.write_str(self.path.getRawInputString())?;
        if let Some(tag) = self.tag { write!(out, ":{tag}")?; }
        Ok(())
    }
}

pub(crate) fn collectPathSpecifiers<'a>(
    args: &'a ParsedArguments<'_>, field: &str,
) -> HtsResult<Vec<ReadPathSpecifier<'a>>> {
    let tags = args.tags(field);
    args.values(field).iter().enumerate().map(|(index, raw)| {
        let path = HtsPath::new(raw).map_err(|error| Failure(2, error.to_string()))?;
        Ok(ReadPathSpecifier { path, tag: tags.get(index).and_then(Option::as_deref) })
    }).collect()
}

pub struct ReadInputArguments<'a> {
    readIndices: Vec<ReadPathSpecifier<'a>>,
    readValidationStringency: Option<ValidationStringency>,
}

impl<'a> ReadInputArguments<'a> {
    pub fn new(args: &'a ParsedArguments<'_>) -> HtsResult<Self> {
        // GATK's ReadConstants default differs from the reader factory's.
        let policy = match args.get(readValidationStringency.name) {
            None => Some(ValidationStringency::SILENT),
            Some("null") => None,
            Some(raw) => Some(ValidationStringency::valueOf(raw).map_err(|_| Failure(1, format!(
                "Argument read-validation-stringency has a bad value: {raw}. '{raw}' is not a valid value for ValidationStringency. Allowed values are Possible values: {{STRICT, LENIENT, SILENT}} "
            )))?),
        };
        Ok(Self {
            readIndices: collectPathSpecifiers(args, readIndices.name)?,
            readValidationStringency: policy,
        })
    }
}

fn paths<'p>(specs: &'p [ReadPathSpecifier<'_>]) -> HtsResult<Vec<&'p Path>> {
    specs.iter().map(|source| {
        source.path.toPath().map_err(|error| Failure(2, error.to_string()))
    }).collect()
}

pub trait ReadInputArgumentCollection {
    fn arguments(&self) -> &ReadInputArguments<'_>;
    fn getReadPathSpecifiers(&self) -> &[ReadPathSpecifier<'_>];

    fn getReadPaths(&self) -> HtsResult<Vec<&Path>> {
        paths(self.getReadPathSpecifiers())
    }

    fn getReadIndexPaths(&self) -> HtsResult<Option<Vec<&Path>>> {
        let indices = &self.arguments().readIndices;
        if indices.is_empty() { Ok(None) } else { paths(indices).map(Some) }
    }

    fn getReadValidationStringency(&self) -> Option<ValidationStringency> {
        self.arguments().readValidationStringency
    }
}
