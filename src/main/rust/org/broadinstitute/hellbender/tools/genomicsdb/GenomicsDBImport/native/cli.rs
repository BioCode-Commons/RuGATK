//! Local GenomicsDBImport and read-only workspace interval export.
//! Resolve capabilities before opening inputs. Once an import starts its
//! failure is final, including failures after individual partitions finish.
use crate::{
    failure::{Failure, HtsResult},
    gatk_tool_native,
    genomicsdb_import_native::metadata::{initialize_mappings, ImportFiles, Source},
    joint_arguments::{Action, JointArguments},
};
use std::{fmt::Display, io, path::Path};

#[path = "command_line.rs"]
pub(crate) mod command_line;
#[path = "interval_list.rs"]
mod interval_list;

fn unsupported(reason: &str) -> Failure {
    Failure(
        69,
        format!("Native GenomicsDBImport cannot yet honor {reason}"),
    )
}

fn input_error(reason: impl Display) -> Failure {
    Failure(2, reason.to_string())
}

/// GenomicsDBLibLoader extracts its library under java.io.tmpdir. The
/// value set by CommandLineProgram can still contain percent escapes after
/// the original path has passed read/write checks. Preserve the failure
/// before publishing a workspace marker or opening an output VCF.
pub(crate) fn check_genomicsdb_tmp(path: Option<&Path>) -> HtsResult<()> {
    let Some(path) = path else { return Ok(()) };
    let reason = match path.metadata() {
        Ok(meta) if meta.is_dir() => return Ok(()),
        Ok(_) => "Not a directory",
        Err(err) => match err.kind() {
            io::ErrorKind::NotFound => "No such file or directory",
            io::ErrorKind::NotADirectory => "Not a directory",
            io::ErrorKind::PermissionDenied => "Permission denied",
            _ => return Err(Failure(1, format!("java.io.IOException: {err}"))),
        },
    };
    Err(Failure(1, format!("java.io.IOException: {reason}")))
}

use crate::genomicsdb_import_native::initializeIntervalsFromDictionary as initialize_intervals;

pub fn run(args: &JointArguments) -> HtsResult<()> {
    let Action::Import(options) = &args.action else {
        return Err(unsupported("a non-import action"));
    };
    args.require_supported(&[
        "genomicsdb-workspace-path",
        "genomicsdb-update-workspace-path",
        "export-compatible-workspace",
        "output-interval-list-to-file",
        "genomicsdb-vcf-buffer-size",
        "genomicsdb-segment-size",
        "batch-size",
        "consolidate",
        "sample-name-map",
        "header",
        "reference",
        "input",
        "sequence-dictionary",
        "disable-sequence-dictionary-validation",
        "genomicsdb-shared-posixfs-optimizations",
        "variant",
        "intervals",
        "exclude-intervals",
        "interval-set-rule",
        "interval-padding",
        "interval-exclusion-padding",
        "interval-merging-rule",
        "reader-threads",
        "max-num-intervals-to-import-in-parallel",
        "merge-input-intervals",
        "bypass-feature-reader",
        "validate-sample-name-map",
        "overwrite-existing-genomicsdb-workspace",
        "add-output-vcf-command-line",
        "verbosity",
        "QUIET",
        "tmp-dir",
    ])
    .map_err(|e| Failure(e.exit_code(), e.to_string()))?;

    if let Some(destination) = args.get("export-compatible-workspace") {
        let source = args.get("genomicsdb-update-workspace-path")
            .ok_or_else(|| input_error("Missing source workspace"))?;
        if source.contains(':') || destination.contains(':') {
            return Err(unsupported("URI paths"));
        }
        let temp = crate::command_line_program_native::checkedTempPath(args.get("tmp-dir"))?;
        check_genomicsdb_tmp(temp.as_deref())?;
        rugatk_genomicsdb::genomicsdb::variant_storage_manager::export_compatible_workspace(
            Path::new(source), Path::new(destination),
        ).map_err(input_error)?;
        println!("Tool returned:\ntrue");
        return Ok(());
    }

    // Export and incremental import share --genomicsdb-update-workspace-path.
    // Never route an update through the new-workspace importer.
    if options.incremental && !options.get_intervals_from_existing_workspace {
        return Err(unsupported("--genomicsdb-update-workspace-path"));
    }
    let temp = crate::command_line_program_native::checkedTempPath(args.get("tmp-dir"))?;
    if options.overwrite_existing_workspace {
        return Err(unsupported(
            "--overwrite-existing-genomicsdb-workspace true",
        ));
    }
    // GenomicsDBImporter 1.5.5 constructs its callsets from the map's
    // keys or paths. ImportConfig stores validateSampleToReaderMap but
    // neither of these overloads consults that flag.
    if args.get("header").is_some() && !args.values("variant").is_empty() {
        return Err(unsupported("--header in combination with --variant"));
    }
    let workspace = args
        .workspace()
        .ok_or_else(|| input_error("Missing GenomicsDB workspace"))?;
    if workspace.contains(':') {
        return Err(unsupported("URI paths"));
    }
    let input_path = |name: &str| {
        args.get(name).map(crate::io_utils::getLocalPath).transpose().map_err(|error| {
            if error.kind() == io::ErrorKind::Unsupported {
                unsupported("URI paths")
            } else {
                input_error(error)
            }
        })
    };
    let sample_map = input_path("sample-name-map")?;
    let header = input_path("header")?;
    let inputs = match sample_map.as_deref() {
        Some(path) => Source::SampleNameMap {
            path: Path::new(path),
            header: header.as_deref(),
        },
        None => Source::Variants(args.values("variant")),
    };
    if options.get_intervals_from_existing_workspace {
        check_genomicsdb_tmp(temp.as_deref())?;
        return interval_list::run(args, Path::new(workspace), inputs, options.bypass_feature_reader);
    }
    let (mappings, merged_dictionary) = initialize_mappings(
        inputs,
        options.bypass_feature_reader,
        command_line::get_default_tool_vcf_header_lines(args, options)?,
    )
    .map_err(input_error)?;
    let dictionary = mappings.dictionary.as_slice();
    let intervals = initialize_intervals(args, &merged_dictionary, options.merge_input_intervals)?;
    drop(merged_dictionary);
    let opened = gatk_tool_native::open_input_headers(args)?;
    // An override supplies both the merged header and the sole registered
    // feature dictionary. Ordinary -V arguments are handled by the importer.
    let features: Vec<_> = args.get("header").map(|_| dictionary).into_iter().collect();
    opened.validate_sequence_dictionaries(Some(dictionary), &features)?;
    check_genomicsdb_tmp(temp.as_deref())?;
    if intervals.is_empty() {
        // onTraversalStart creates the TileDB marker before GenomicsDBImporter
        // reads column partition 0. An empty feature file or only unmapped
        // loci leaves no partitions. No VID, header or callset is written.
        let path = std::path::absolute(workspace).map_err(input_error)?;
        crate::genomicsdb_import_native::metadata::create_workspace(&path)
            .map_err(input_error)?;
        return Err(Failure(3, "java.lang.IndexOutOfBoundsException: Index: 0".into()));
    }
    let config = ImportFiles {
        workspace: Path::new(workspace),
        intervals: &intervals,
        batch_size: options.batch_size,
        max_intervals_in_parallel: options.max_intervals_in_parallel,
        buffer_size: options.vcf_buffer_size,
        segment_size: options.segment_size,
        consolidate: options.consolidate,
        shared_posix: options.shared_posix,
    };
    // The original importer uses reader-threads only when FeatureReaders
    // are built. Here each GenomicsDB partition opens its own input files.
    let tmpdir = temp.unwrap_or_else(std::env::temp_dir);
    let reader_tmpdir = (!options.bypass_feature_reader).then_some(tmpdir.as_path());
    mappings
        .import_with_mode(
            &config,
            reader_tmpdir.map(|d| (d, options.reader_threads)),
            |_, _| Ok(()),
        )
        .map_err(|e| match e.kind() {
            io::ErrorKind::Other => Failure(3, e.to_string()),
            _ => input_error(e),
        })?;
    println!("Tool returned:\ntrue");
    Ok(())
}
