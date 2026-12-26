//! IndexFeatureFile.doWork, default index names and index selection.
#![allow(non_snake_case)]
use crate::{
    failure::HtsResult,
    feature_manager_native::{getCodecForFile, Codec},
    variant_walker::native::{arguments, report, user},
};
use ruhtsjdk::htsjdk::{
    io::{HtsPath, IOPath},
    samtools::util::IOUtil,
    tribble::{
        index::{FactoryCodec, Index, IndexFactory, LoadedIndex},
        Tribble, TribbleException,
    },
};
use std::{
    ffi::OsStr,
    io,
    path::{Path, PathBuf},
    process::ExitCode,
};

const OPTIMAL_GVCF_INDEX_BIN_SIZE: i32 = 128000;
const GVCF_FILE_EXTENSION: &str = ".g.vcf";

fn determineFileName(
    index: &LoadedIndex,
    path: &Path,
    output: Option<&HtsPath>,
) -> HtsResult<PathBuf> {
    if let Some(output) = output {
        return Ok(output.toPath().map_err(user)?.to_owned());
    }
    match index {
        LoadedIndex::Tabix(_) => Tribble::tabixIndexPath(path),
        _ => Tribble::indexPath(path),
    }
    .map_err(user)
}

fn indexError(path: &Path, error: io::Error) -> crate::failure::Failure {
    if let Some(e) = error
        .get_ref()
        .and_then(|e| e.downcast_ref::<crate::failure::Failure>())
    {
        return crate::failure::Failure(e.0, e.1.clone());
    }
    let detail = if let Some(e) = error
        .get_ref()
        .and_then(|e| e.downcast_ref::<TribbleException>())
    {
        if let Some(failure) = e
            .getCause()
            .and_then(|cause| cause.downcast_ref::<crate::failure::Failure>())
        {
            return crate::failure::Failure(failure.0, failure.1.clone());
        }
        format!("{}: {}", e.getClassName().replace('$', "."), e.getMessage())
    } else {
        format!("htsjdk.tribble.TribbleException: {error}")
    };
    user(format!(
        "Error while trying to create index for {}. Error was: {detail}",
        path.display()
    ))
}

fn createAppropriateIndexInMemory(
    feature: &HtsPath,
    output: Option<&HtsPath>,
    codec: &mut impl FactoryCodec,
) -> HtsResult<LoadedIndex> {
    let path = feature.toPath().map_err(user)?;
    if IOUtil::hasBlockCompressedExtensionPath(path) {
        if output.is_some_and(|p| !p.getURIString().ends_with(".tbi")) {
            return Err(user(format!(
                "The index for {} must be written to a file with a \".tbi\" extension",
                feature.getRawInputString()
            )));
        }
        IndexFactory::createTabixIndex(path, codec, None).map(LoadedIndex::Tabix)
    } else if feature.getURIString().ends_with(GVCF_FILE_EXTENSION) {
        IndexFactory::createLinearIndexWithBinSize(path, codec, OPTIMAL_GVCF_INDEX_BIN_SIZE)
            .map(LoadedIndex::Linear)
    } else {
        IndexFactory::createDynamicIndex(path, codec)
    }
    .map_err(|e| indexError(path, e))
}

fn doWork(input: &str, output: Option<&str>) -> HtsResult<PathBuf> {
    let feature = HtsPath::new(input).map_err(user)?;
    let path = feature.toPath().map_err(user)?;
    let uri = feature.getURIString();
    if std::fs::File::open(path).is_err() {
        return Err(user(format!("Couldn't read file {uri}")));
    }
    let output = output.map(HtsPath::new).transpose().map_err(user)?;
    let output = output.as_ref();
    let index = match getCodecForFile(uri)? {
        Codec::Text(mut c) => createAppropriateIndexInMemory(&feature, output, &mut c),
        Codec::Gtf(mut c) => createAppropriateIndexInMemory(&feature, output, &mut c),
        Codec::Bcf(mut c) => createAppropriateIndexInMemory(&feature, output, &mut c),
        Codec::Vcf(c) if uri.ends_with(".g.vcf.gz") || uri.ends_with(GVCF_FILE_EXTENSION) => {
            createAppropriateIndexInMemory(&feature, output, &mut c.intoIndexCodec())
        }
        Codec::Vcf(mut c) => createAppropriateIndexInMemory(&feature, output, &mut c),
        Codec::Vcf3(mut c) => createAppropriateIndexInMemory(&feature, output, &mut c),
        Codec::IntervalList(mut c) => createAppropriateIndexInMemory(&feature, output, &mut c),
        Codec::Bed(mut c) => createAppropriateIndexInMemory(&feature, output, &mut c),
        Codec::Gff(mut c) => createAppropriateIndexInMemory(&feature, output, &mut c),
    }?;
    let indexPath = determineFileName(&index, path, output)?;
    index.writePath(&indexPath).map_err(|_| {
        user(format!(
            "Could not write index to file {}",
            indexPath.display()
        ))
    })?;
    Ok(indexPath)
}

fn execute(args: &[impl AsRef<OsStr>]) -> HtsResult<()> {
    let (mut input, mut output) = (None, None);
    let intervals = arguments(args, |key, value| {
        let (slot, option) = match key {
            "I" | "input" => (&mut input, "I/input"),
            "O" | "output" => (&mut output, "O/output"),
            _ => return Err(format!("{key} is not a recognized option").into()),
        };
        if slot.replace(value).is_some() {
            return Err(format!(
                "Illegal argument value: Argument '{option}' cannot be specified more than once."
            )
            .into());
        }
        Ok(())
    })?;
    if !intervals.is_empty() {
        return Err("L is not a recognized option".into());
    }
    let input = input.ok_or("Argument input was missing: Argument 'input' is required")?;
    let path = doWork(input, output)?;
    println!("Tool returned:\n{}", path.display());
    Ok(())
}

pub fn run_cli_os(args: &[impl AsRef<OsStr>]) -> ExitCode {
    report(execute(args))
}
