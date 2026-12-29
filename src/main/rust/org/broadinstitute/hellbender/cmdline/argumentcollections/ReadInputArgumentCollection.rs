//! Shared named inputs, optional index paths and read validation policy.
#![allow(non_snake_case)]
use crate::{
    failure::{Failure, HtsResult},
    joint_arguments::SourcePath,
};
use ruhtsjdk::htsjdk::{
    io::{HtsPath, IOPath},
    samtools::ValidationStringency,
};
use rupicard_barclay::argparser::command_line_argument_parser::{ArgumentSpec, ParsedArguments};
use std::path::PathBuf;

pub const READ_INDEX: ArgumentSpec<'static> =
    ArgumentSpec::new("read-index", "read-index", false, true);
pub const READ_VALIDATION_STRINGENCY: ArgumentSpec<'static> =
    ArgumentSpec::new("read-validation-stringency", "VS", false, false);

/// Barclay constructs the paths while binding arguments. The command opens
/// readers later, only after loading its master dictionary and reference.
pub(crate) struct BoundReadPaths<'a> {
    pub(crate) sources: Vec<HtsPath>,
    pub(crate) indices: &'a [String],
    pub(crate) index_sources: Vec<HtsPath>,
}

impl<'a> BoundReadPaths<'a> {
    fn construct(name: &str, values: &[String]) -> HtsResult<Vec<HtsPath>> {
        values.iter()
            .map(|raw| HtsPath::new(raw).map_err(|_| crate::gatk_path::argumentFailure(name, raw)))
            .collect()
    }

    pub(crate) fn bind(args: &'a ParsedArguments<'_>) -> HtsResult<Self> {
        let sources = Self::construct("input", args.values("input"))?;
        let indices = args.values(READ_INDEX.name);
        let index_sources = Self::construct(READ_INDEX.name, indices)?;
        Ok(Self { sources, indices, index_sources })
    }

    // Construct discarded paths before applying a collection clear. Only an
    // untagged null operand can clear a collection. A path from a list file or
    // a tagged argument named "null" remains an ordinary input.
    pub(crate) fn bindRequiredInputs(args: &ParsedArguments<'_>) -> HtsResult<Vec<HtsPath>> {
        if let Some((prior, _)) = args.clearedGroups("input").next() {
            // Reject the first clear of the required collection, without
            // consulting any later occurrence that might refill the inputs.
            for raw in prior {
                HtsPath::new(raw).map_err(|_| crate::gatk_path::argumentFailure("input", raw))?;
            }
            if !prior.is_empty() || args.occurrences()
                .find(|(key, _)| *key == "input")
                .is_some_and(|(_, value)| value != Some("null"))
            {
                if let Some(warning) = args.warnings.iter().find(|s| s.ends_with(": I/input.")) {
                    eprintln!("WARN  NamedArgumentDefinition - {warning}");
                }
            }
            return Err(Failure(1, r#"Non "null" value must be provided for 'I/input'"#.into()));
        }
        Self::construct("input", args.values("input"))
    }

    pub(crate) fn bindIndices(args: &ParsedArguments<'_>) -> HtsResult<Vec<HtsPath>> {
        crate::gatk_path::validateClearedPaths(args, READ_INDEX.name, None)?;
        Self::construct(READ_INDEX.name, args.values(READ_INDEX.name))
    }

    pub(crate) fn bindOptionalInputs(args: &ParsedArguments<'_>) -> HtsResult<Vec<HtsPath>> {
        crate::gatk_path::validateClearedPaths(args, "input", None)?;
        Self::construct("input", args.values("input"))
    }

    pub(crate) fn bindRemaining(args: &'a ParsedArguments<'_>, sources: Vec<HtsPath>) -> HtsResult<Self> {
        let indices = args.values(READ_INDEX.name);
        let index_sources = Self::bindIndices(args)?;
        Ok(Self { sources, indices, index_sources })
    }

    /// The parser's option traversal depends on the tool's registered
    /// arguments. This order concerns construction only, not opening files.
    pub(crate) fn bindIndicesFirst(args: &'a ParsedArguments<'_>) -> HtsResult<Self> {
        let index_sources = Self::bindIndices(args)?;
        let indices = args.values(READ_INDEX.name);
        let sources = Self::bindOptionalInputs(args)?;
        Ok(Self { sources, indices, index_sources })
    }
}

pub struct ReadInputArguments<'a> {
    readIndices: &'a [String],
    readValidationStringency: Option<ValidationStringency>,
}

/// Commands that expose only -VS do not need a full read input collection.
/// An explicit null is checked only when a reader consumes this policy.
pub(crate) fn bindReadValidationStringency(
    args: &ParsedArguments<'_>,
) -> HtsResult<Option<ValidationStringency>> {
    Ok(match args.get(READ_VALIDATION_STRINGENCY.name).unwrap_or("SILENT") {
        "SILENT" => Some(ValidationStringency::SILENT),
        "LENIENT" => Some(ValidationStringency::LENIENT),
        "STRICT" => Some(ValidationStringency::STRICT),
        "null" => None,
        raw => return Err(Failure(1, format!(
            "Argument read-validation-stringency has a bad value: {raw}. '{raw}' is not a valid value for ValidationStringency. Allowed values are Possible values: {{STRICT, LENIENT, SILENT}} "
        ))),
    })
}

impl<'a> ReadInputArguments<'a> {
    pub fn new(args: &'a ParsedArguments<'_>) -> HtsResult<Self> {
        let policy = bindReadValidationStringency(args)?;
        Ok(Self {
            readIndices: args.values(READ_INDEX.name),
            readValidationStringency: policy,
        })
    }
}

fn toPath(name: &str, raw: &str) -> HtsResult<PathBuf> {
    let spec = HtsPath::new(raw).map_err(|_| crate::gatk_path::argumentFailure(name, raw))?;
    spec.toPath()
        .map(PathBuf::from)
        .map_err(crate::gatk_path::inputPathFailure)
}

pub trait ReadInputArgumentCollection {
    fn arguments(&self) -> &ReadInputArguments<'_>;
    fn getReadPathSpecifiers(&self) -> impl ExactSizeIterator<Item = SourcePath<'_>>;

    fn getReadPaths(&self) -> HtsResult<Vec<PathBuf>> {
        self.getReadPathSpecifiers().map(|s| toPath("input", s.raw)).collect()
    }

    /// Callers resolve all explicit index paths before checking their count
    /// or opening any reader, as in GATKTool.initializeReads.
    fn getReadIndexPaths(&self) -> Option<impl ExactSizeIterator<Item = HtsResult<PathBuf>> + '_> {
        let indices = self.arguments().readIndices;
        (!indices.is_empty()).then(|| indices.iter().map(|s| toPath(READ_INDEX.name, s)))
    }

    fn getReadValidationStringency(&self) -> Option<ValidationStringency> {
        self.arguments().readValidationStringency
    }
}
