//! Build the complete native PathSeq reference taxonomy database.
#![allow(non_snake_case)]
use crate::{
    command_line_program_native::runFileCommandWithSetup,
    failure::{Failure, HtsResult},
    gatk_path::GATKPath,
    main_program::ToolUsage,
    ps_build_reference_taxonomy_utils as taxonomy,
    ps_taxonomy_database::PSTaxonomyDatabase,
    reference_data_source_native::{self, ReferenceDataSource},
    user_exception::UserException,
};
use rupicard_barclay::argparser::command_line_argument_parser::{
    ArgumentSpec as Spec, ParsedArguments,
};
use rupicard_jdk::java::lang::{integer, j_str::JStr};
use std::{ffi::OsStr, process::ExitCode};
const FIELDS: &[Spec<'static>] = &[
    Spec::new("output", "O", false, false).required(),
    Spec::new("refseq-catalog", "RC", false, false),
    Spec::new("genbank-catalog", "GC", false, false),
    Spec::new("tax-dump", "TD", false, false).required(),
    Spec::new(
        "min-non-virus-contig-length",
        "min-non-virus-contig-length",
        false,
        false,
    ),
    Spec::new("reference", "R", false, false)
        .required()
        .taggable(),
];
fn nullable<'a>(args: &'a ParsedArguments<'_>, name: &str) -> Option<&'a str> {
    args.get(name).filter(|s| *s != "null")
}
fn bind(args: &ParsedArguments<'_>) -> HtsResult<i32> {
    let _ = GATKPath::fromArguments(args, "reference")?;
    let name = "min-non-virus-contig-length";
    let Some(raw) = args.get(name) else {
        return Ok(0);
    };
    if raw == "null" {
        return Err(Failure(
            1,
            format!(
                "Illegal argument value: Argument '{name}/{name}' is not a nullable argument type."
            ),
        ));
    }
    let n=integer::parseInt(&JStr::from(raw)).map_err(|_|Failure(1,format!("Argument {name} has a bad value: {raw}. Failure constructing 'Integer' from the string '{raw}'.")))?;
    if n < 0 {
        return Err(Failure(
            1,
            format!("Argument {name} has a bad value: {raw}. minimum allowed value 0"),
        ));
    }
    Ok(n)
}
fn doWork(args: &ParsedArguments<'_>, min: i32) -> HtsResult<()> {
    let refseq = nullable(args, "refseq-catalog");
    let genbank = nullable(args, "genbank-catalog");
    if refseq.is_none() && genbank.is_none() {
        return Err(UserException::BadInput(
            "At least one of --refseq-catalog or --genbank-catalog must be specified",
        ));
    }
    let reference = GATKPath::fromArguments(args, "reference")?.ok_or_else(|| {
        Failure(
            3,
            "java.lang.NullPointerException: Null reference path".into(),
        )
    })?;
    let source = reference_data_source_native::ofPath(reference.toPath()?)?;
    let mut props = taxonomy::TaxonMap::new();
    let accessions = taxonomy::parseReferenceRecords(
        source.getSequenceDictionary()?.getSequences(),
        &mut props,
    )?;
    let mut missing = None;
    if let Some(path) = refseq {
        let mut reader = taxonomy::getBufferedReaderGz(path)?;
        missing = Some(taxonomy::parseCatalog(
            &mut reader,
            &accessions,
            &mut props,
            false,
            None,
        )?);
    }
    if let Some(path) = genbank {
        let mut reader = taxonomy::getBufferedReaderGz(path)?;
        missing = Some(taxonomy::parseCatalog(
            &mut reader,
            &accessions,
            &mut props,
            true,
            missing.as_ref(),
        )?);
    }
    if let Some(missing) = missing {
        taxonomy::warnWithLogger(
            "PathSeqBuildReferenceTaxonomy",
            missing
                .keySet()
                .map(|k| k.as_ref().unwrap().to_string_lossy()),
            "Did not find entries in the catalog for the following reference accessions",
        );
    }
    let dump = nullable(args, "tax-dump").ok_or_else(|| {
        Failure(
            3,
            "java.lang.NullPointerException: Null taxonomy dump path".into(),
        )
    })?;
    taxonomy::parseNamesFile(
        &mut taxonomy::getBufferedReaderTarGz(dump, "names.dmp")?,
        &mut props,
    )?;
    let absent = taxonomy::parseNodesFile(
        &mut taxonomy::getBufferedReaderTarGz(dump, "nodes.dmp")?,
        &mut props,
    )?;
    taxonomy::warnWithLogger("PathSeqBuildReferenceTaxonomy", absent.iter().map(i32::to_string),"Did not find entry from reference sequence names or the names file for following some tax ID's. Setting name to tax_<tax ID>");
    let tree = taxonomy::buildTaxonomicTree(&props)?;
    taxonomy::removeUnusedTaxIds(&mut props, &tree);
    let map = taxonomy::buildAccessionToTaxIdMap(&props, &tree, min)?;
    let output = nullable(args, "output")
        .ok_or_else(|| Failure(3, "java.lang.NullPointerException: Null output path".into()))?;
    taxonomy::writeTaxonomyDatabase(output, &PSTaxonomyDatabase::new(tree, map))
}
pub fn run_os(args: &[impl AsRef<OsStr>]) -> ExitCode {
    runFileCommandWithSetup(
        args,
        FIELDS,
        ToolUsage::PathSeqBuildReferenceTaxonomy,
        None,
        bind,
        doWork,
    )
}
