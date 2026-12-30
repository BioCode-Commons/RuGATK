//! Native PathSeqBuildKmers command, retaining PathSeq's interoperable formats.
#![allow(non_snake_case)]
use crate::{
    command_line_program_native::runFileCommandWithSetup,
    failure::{Failure, HtsResult},
    gatk_path::GATKPath,
    main_program::ToolUsage,
    ps_kmer_bloom_filter::PSKmerBloomFilter,
    ps_kmer_set::PSKmerSet,
    ps_kmer_utils as kmers,
    ps_utils::parseMask,
    reference_file_spark_source::ReferenceFileSparkSource,
    sv_kmer_short::SVKmerShort,
};
use rupicard_barclay::argparser::command_line_argument_parser::{
    ArgumentSpec as Spec, ParsedArguments,
};
use rupicard_jdk::java::lang::{double, integer, j_str::JStr};
use std::{ffi::OsStr, process::ExitCode};

const FIELDS: &[Spec<'static>] = &[
    Spec::new("output", "O", false, false).required(),
    Spec::new("reference", "R", false, false)
        .required()
        .taggable(),
    Spec::new("bloom-false-positive-probability", "P", false, false),
    Spec::new("kmer-size", "SZ", false, false),
    Spec::new("kmer-mask", "M", false, false),
    Spec::new("kmer-spacing", "SP", false, false),
];

struct Options {
    k: i32,
    spacing: i32,
    fpp: f64,
}
fn argumentError(name: &str, raw: &str, reason: impl std::fmt::Display) -> Failure {
    Failure(
        1,
        format!("Argument {name} has a bad value: {raw}. {reason}"),
    )
}
fn primitiveNull(name: &str) -> Failure {
    let short = match name {
        "kmer-size" => "SZ",
        "kmer-spacing" => "SP",
        _ => "P",
    };
    Failure(
        1,
        format!(
            "Illegal argument value: Argument '{short}/{name}' is not a nullable argument type."
        ),
    )
}
fn integerArg(
    args: &ParsedArguments<'_>,
    name: &str,
    default: i32,
    min: i32,
    max: Option<i32>,
) -> HtsResult<i32> {
    let Some(raw) = args.get(name) else {
        return Ok(default);
    };
    if raw == "null" {
        return Err(primitiveNull(name));
    }
    let value = integer::parseInt(&JStr::from(raw)).map_err(|_| {
        argumentError(
            name,
            raw,
            format!("Failure constructing 'Integer' from the string '{raw}'."),
        )
    })?;
    if let Some(max) = max.filter(|&max| value < min || value > max) {
        return Err(argumentError(
            name,
            raw,
            format!("allowed range [{min}, {max}]."),
        ));
    }
    if value < min {
        return Err(argumentError(
            name,
            raw,
            format!("minimum allowed value {min}"),
        ));
    }
    Ok(value)
}
fn bind(args: &ParsedArguments<'_>) -> HtsResult<Options> {
    // Field order matches the upstream typed-argument binding order.
    let _reference = GATKPath::fromArguments(args, "reference")?;
    let name = "bloom-false-positive-probability";
    let raw = args.get(name).unwrap_or("0.0");
    if raw == "null" {
        return Err(primitiveNull(name));
    }
    let fpp = double::parseDouble(&JStr::from(raw)).map_err(|_| {
        argumentError(
            name,
            raw,
            format!("Failure constructing 'Double' from the string '{raw}'."),
        )
    })?;
    if fpp < 0.0 || fpp > 1.0 {
        return Err(argumentError(name, raw, "allowed range [0.0, 1.0]."));
    }
    let k = integerArg(args, "kmer-size", 31, 1, Some(31))?;
    let spacing = integerArg(args, "kmer-spacing", 1, 1, None)?;
    Ok(Options { k, spacing, fpp })
}
fn doWork(args: &ParsedArguments<'_>, options: Options) -> HtsResult<()> {
    let path = GATKPath::fromArguments(args, "reference")?.ok_or_else(|| {
        Failure(
            3,
            "java.lang.NullPointerException: Cannot invoke \"org.broadinstitute.hellbender.engine.GATKPath.toPath()\" because \"referenceSpecifier\" is null".into(),
        )
    })?;
    let reference = ReferenceFileSparkSource::new(path.asHtsPath())?;
    let maskArg = args
        .get("kmer-mask")
        .filter(|value| *value != "null")
        .map(JStr::from);
    let mask = SVKmerShort::getMask(&parseMask(maskArg.as_ref(), options.k)?, options.k);
    let lists =
        kmers::getMaskedKmersFromLocalReference(&reference, options.k, options.spacing, mask)?;
    // Duplicates count towards allocation and the stored theoretical Bloom FPP.
    let numLongs = kmers::longArrayCollectionSize(&lists);
    let output = || {
        args.get("output").filter(|value| *value != "null")
        .ok_or_else(|| Failure(3, "java.lang.NullPointerException: Cannot invoke \"String.toLowerCase()\" because \"uri\" is null".into()))
    };
    if options.fpp > 0.0 {
        let filter = kmers::longArrayCollectionToBloomFilter(&lists, numLongs, options.fpp)?;
        kmers::writeKmerBloomFilter(
            output()?,
            &PSKmerBloomFilter::new(filter, options.k, mask, numLongs),
        )
    } else {
        let set = kmers::longArrayCollectionToSet(&lists, numLongs)?;
        kmers::writeKmerSet(output()?, &PSKmerSet::new(set, options.k, mask))
    }
}
pub fn run_os(args: &[impl AsRef<OsStr>]) -> ExitCode {
    runFileCommandWithSetup(
        args,
        FIELDS,
        ToolUsage::PathSeqBuildKmers,
        None,
        bind,
        doWork,
    )
}

#[cfg(test)]
mod tests {
    use super::*;
    use rupicard_barclay::argparser::command_line_argument_parser::CommandLineArgumentParser;

    #[test]
    fn ps_kmer_typed_arguments_match_official_boundary_diagnostics() {
        // Expected messages were captured from the pinned GATK 4.7 CLI.
        let parser = CommandLineArgumentParser::new(FIELDS);
        for (option, value, expected) in [
            ("-SZ", "0", "Argument kmer-size has a bad value: 0. allowed range [1, 31]."),
            ("-SZ", "32", "Argument kmer-size has a bad value: 32. allowed range [1, 31]."),
            ("-P", "-0.1", "Argument bloom-false-positive-probability has a bad value: -0.1. allowed range [0.0, 1.0]."),
            ("-SP", "0", "Argument kmer-spacing has a bad value: 0. minimum allowed value 1"),
            ("-SZ", "null", "Illegal argument value: Argument 'SZ/kmer-size' is not a nullable argument type."),
            ("-SP", "null", "Illegal argument value: Argument 'SP/kmer-spacing' is not a nullable argument type."),
            ("-P", "null", "Illegal argument value: Argument 'P/bloom-false-positive-probability' is not a nullable argument type."),
        ] {
            let tokens = ["-R", "reference.fa", "-O", "output", option, value].map(str::to_owned);
            let args = parser.parseArguments(&tokens).unwrap();
            let error = bind(&args).err().expect("rejected primitive argument");
            assert_eq!(error.0, 1); assert_eq!(error.1, expected);
        }
        let tokens = ["-R", "reference.fa", "-O", "output", "-P", "NaN"].map(str::to_owned);
        let args = parser.parseArguments(&tokens).unwrap();
        assert!(bind(&args).unwrap().fpp.is_nan());
    }
}
