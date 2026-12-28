//! Parsed local argument paths. Barclay has already checked the tag
//! syntax and preserves attribute order when expanding argument files.
#![allow(non_snake_case)]

use crate::{failure::{Failure, HtsResult}, queryname_sam::scalarGATKPath};
use ruhtsjdk::htsjdk::io::{HtsPath, IOPath};
use rupicard_barclay::argparser::command_line_argument_parser::ParsedArguments;
use std::{fmt, path::Path};

pub struct GATKPath<'a> {
    pub path: HtsPath,
    tag: Option<&'a str>,
}

impl<'a> GATKPath<'a> {
    pub(crate) fn fromArgument(raw: &str, tag: Option<&'a str>) -> HtsResult<Self> {
        let path = HtsPath::new(raw).map_err(|error| Failure(2, error.to_string()))?;
        Ok(Self { path, tag })
    }

    pub(crate) fn scalar(args: &'a ParsedArguments<'_>, name: &str) -> HtsResult<Option<Self>> {
        scalarGATKPath(args, name)
            .map(|raw| Self::fromArgument(raw, args.tags(name).first().and_then(Option::as_deref)))
            .transpose()
    }

    pub fn toPath(&self) -> HtsResult<&Path> {
        self.path.toPath().map_err(|error| Failure(2, error.to_string()))
    }

    pub fn getTag(&self) -> Option<&'a str> {
        self.tag.and_then(|tag| tag.split(',').next())
    }

    /// An untagged argument has no logical name and an empty attribute map.
    pub fn getTagAttributes(&self) -> impl Iterator<Item = (&'a str, &'a str)> {
        self.tag.unwrap_or_default().split(',').skip(1).filter_map(|pair| pair.split_once('='))
    }
}

impl fmt::Display for GATKPath<'_> {
    fn fmt(&self, out: &mut fmt::Formatter<'_>) -> fmt::Result {
        out.write_str(self.path.getRawInputString())?;
        if let Some(tag) = self.tag { write!(out, ":{tag}")?; }
        Ok(())
    }
}
