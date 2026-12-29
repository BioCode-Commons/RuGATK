//! IndexFeatureFile.doWork, default index names and index selection.
#![allow(non_snake_case)]
use crate::{
    failure::{Failure, HtsResult},
    feature_manager_native::{getCodecForFile, Codec},
    progress_meter::ProgressMeter,
    progress_reporting_delegating_codec::ProgressReportingDelegatingCodec,
    queryname_sam::scalarGATKPath,
    variant_walker::native::user,
};
use ruhtsjdk::htsjdk::{
    io::{HtsPath, IOPath},
    samtools::util::IOUtil,
    tribble::{
        index::{FactoryCodec, Index, IndexFactory, LoadedIndex},
        Tribble, TribbleException,
    },
};
use rupicard_barclay::argparser::command_line_argument_parser::{
    ArgumentSpec as Spec, ParsedArguments,
};
use std::{
    ffi::OsStr,
    io,
    path::{Path, PathBuf},
    process::ExitCode,
};

const OPTIMAL_GVCF_INDEX_BIN_SIZE: i32 = 128000;
const GVCF_FILE_EXTENSION: &str = ".g.vcf";
const FIELDS: &[Spec<'static>] = &[
    Spec::new("input", "I", false, false).taggable().required(),
    Spec::new("output", "O", false, false).taggable(),
];

struct IndexFeatureFile {
    featurePath: Option<HtsPath>,
    outputPath: Option<HtsPath>,
}

fn bind(args: &ParsedArguments<'_>) -> HtsResult<IndexFeatureFile> {
    let path = |key: &str| {
        scalarGATKPath(args, key)
            .map(|raw| {
                HtsPath::new(raw).map_err(|_| {
                    Failure(1, format!(
                        "Argument {key} has a bad value: {raw}. Failure constructing 'GATKPath' from the string '{raw}'."
                    ))
                })
            })
            .transpose()
    };
    Ok(IndexFeatureFile {
        featurePath: path("input")?,
        outputPath: path("output")?,
    })
}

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

fn indexError(path: &Path, error: io::Error) -> Failure {
    if let Some(e) = error
        .get_ref()
        .and_then(|e| e.downcast_ref::<Failure>())
    {
        return Failure(e.0, e.1.clone());
    }
    let detail = if let Some(e) = error
        .get_ref()
        .and_then(|e| e.downcast_ref::<TribbleException>())
    {
        if let Some(failure) = e
            .getCause()
            .and_then(|cause| cause.downcast_ref::<Failure>())
        {
            return Failure(failure.0, failure.1.clone());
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
    tag: Option<&str>,
    codec: impl FactoryCodec,
) -> HtsResult<LoadedIndex> {
    let mut progress = ProgressReportingDelegatingCodec::with_delegatee(
        Some(codec),
        ProgressMeter::DEFAULT_SECONDS_BETWEEN_UPDATES,
    )?.intoFactoryCodec()?;
    let codec = &mut progress;
    let path = feature.toPath().map_err(user)?;
    if IOUtil::hasBlockCompressedExtensionPath(path) {
        if output.is_some_and(|p| !p.getURIString().ends_with(".tbi")) {
            // GATKPath.toString displays the tag only in the diagnostic.
            let suffix = tag.map(|t| format!(":{t}")).unwrap_or_default();
            return Err(user(format!(
                "The index for {}{suffix} must be written to a file with a \".tbi\" extension",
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

fn doWork(args: &ParsedArguments<'_>, tool: IndexFeatureFile) -> HtsResult<()> {
    // A cleared scalar satisfies Barclay's required check. GATK first
    // dereferences it here, after command-line startup has completed.
    let feature = tool.featurePath.as_ref().ok_or_else(|| Failure(
        3,
        r#"java.lang.NullPointerException: Cannot invoke "org.broadinstitute.hellbender.engine.GATKPath.toPath()" because "this.featurePath" is null"#.into(),
    ))?;
    let path = feature.toPath().map_err(user)?;
    // FeatureManager passes Path.toAbsolutePath().toUri() to codecs. For a
    // plain filename HtsPath already computed this URI. An explicit file:
    // URI may instead have a non-canonical prefix or escaped suffix.
    let local = (feature.getRawInputString() == feature.getURIString())
        .then(|| HtsPath::new(&path.to_string_lossy()).map_err(user))
        .transpose()?;
    let uri = local.as_ref().unwrap_or(feature).getURIString();
    if std::fs::File::open(path).is_err() {
        return Err(user(format!("Couldn't read file {uri}")));
    }
    let output = tool.outputPath.as_ref();
    let tag = args.tags("input").first().and_then(Option::as_deref);
    let index = match getCodecForFile(uri)? {
        Codec::Text(c) => createAppropriateIndexInMemory(feature, output, tag, c),
        Codec::Gtf(c) => createAppropriateIndexInMemory(feature, output, tag, c),
        Codec::Bcf(c) => createAppropriateIndexInMemory(feature, output, tag, c),
        Codec::Vcf(c) if uri.ends_with(".g.vcf.gz") || uri.ends_with(GVCF_FILE_EXTENSION) => {
            createAppropriateIndexInMemory(feature, output, tag, c.intoIndexCodec())
        }
        Codec::Vcf(c) => createAppropriateIndexInMemory(feature, output, tag, c),
        Codec::Vcf3(c) => createAppropriateIndexInMemory(feature, output, tag, c),
        Codec::IntervalList(c) => createAppropriateIndexInMemory(feature, output, tag, c),
        Codec::Bed(c) => createAppropriateIndexInMemory(feature, output, tag, c),
        Codec::Gff(c) => createAppropriateIndexInMemory(feature, output, tag, c),
    }?;
    let indexPath = determineFileName(&index, path, output)?;
    index.writePath(&indexPath).map_err(|_| {
        user(format!(
            "Could not write index to file {}",
            indexPath.display()
        ))
    })?;
    if crate::command_line_program_native::infoEnabled() {
        use std::io::Write;
        let _ = writeln!(
            io::stderr().lock(),
            "INFO  IndexFeatureFile - Successfully wrote index to {}",
            indexPath.display()
        );
    }
    println!("Tool returned:\n{}", indexPath.display());
    Ok(())
}

pub fn run_cli_os(args: &[impl AsRef<OsStr>]) -> ExitCode {
    crate::command_line_program_native::runFileCommandWithSetup(
        args,
        FIELDS,
        crate::main_program::ToolUsage::IndexFeatureFile,
        None,
        bind,
        doWork,
    )
}
