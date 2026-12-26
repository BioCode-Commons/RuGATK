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
#[cfg(not(feature = "jvm-free"))]
use {crate::simple_interval::SimpleInterval, std::collections::HashMap};

#[path = "command_line.rs"]
pub(crate) mod command_line;
#[cfg(feature = "jvm-free")]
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
#[cfg(feature = "jvm-free")]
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

#[cfg(feature = "jvm-free")]
fn initialize_intervals(
    args: &JointArguments,
    dictionary: &[(String, i32)],
    span: bool,
) -> HtsResult<Vec<(String, i32, i32)>> {
    use ruhtsjdk::htsjdk::samtools::{SAMSequenceDictionary, SAMSequenceRecord};
    if args.values("intervals").is_empty() && args.values("exclude-intervals").is_empty() {
        return Err(input_error("No intervals specified"));
    }
    let mut dict = SAMSequenceDictionary::new();
    for (name, length) in dictionary {
        dict.addSequence(SAMSequenceRecord::new(name, *length).map_err(input_error)?)
            .map_err(input_error)?;
    }
    let intervals = args.traversal_intervals(&dict, span)?;
    Ok(intervals.into_iter().map(|interval| {
        (interval.getContig().to_owned(), interval.getStart(), interval.getEnd())
    }).collect())
}

/// The standalone importer omits the GATK interval file readers.
/// The default GATK interval set rule is UNION and its merging rule ALL.
/// --merge-input-intervals additionally spans gaps within a single contig.
#[cfg(not(feature = "jvm-free"))]
fn initialize_intervals(
    args: &JointArguments,
    dictionary: &[(String, i32)],
    span: bool,
) -> HtsResult<Vec<(String, i32, i32)>> {
    let specs = args.values("intervals");
    if specs.is_empty() {
        return Err(input_error("No intervals specified"));
    }
    let index: HashMap<_, _> = dictionary
        .iter()
        .enumerate()
        .map(|(i, (k, _))| (k.as_str(), i))
        .collect();
    let mut regions = Vec::with_capacity(specs.len());
    for spec in specs {
        if let Some(&rank) = index.get(spec.as_str()) {
            regions.push((rank, 1, dictionary[rank].1));
            continue;
        }
        if !spec.contains(':') && Path::new(spec).exists() {
            return Err(unsupported("interval list files"));
        }
        let interval = SimpleInterval::parse(Some(spec)).map_err(input_error)?;
        let contig = interval.getContig();
        let rank=*index.get(contig).ok_or_else(||input_error(format!("Badly formed genome unclippedLoc: Contig {contig} given as location, but this contig isn't present in the Fasta sequence dictionary")))?;
        let length = dictionary[rank].1;
        let end = if spec.ends_with('+') {
            length
        } else {
            interval.getEnd()
        };
        if interval.getStart() > length || end > length {
            return Err(input_error(format!(
                "Interval {spec} extends beyond the end of contig {contig} ({length})"
            )));
        }
        regions.push((rank, interval.getStart(), end));
    }
    regions.sort_unstable();
    let mut merged: Vec<(String, i32, i32)> = Vec::with_capacity(regions.len());
    for (rank, start, stop) in regions {
        let name = &dictionary[rank].0;
        if let Some((last, _, end)) = merged.last_mut() {
            if last == name && (span || start <= end.saturating_add(1)) {
                *end = (*end).max(stop);
                continue;
            }
        }
        merged.push((name.clone(), start, stop));
    }
    Ok(merged)
}

pub fn run(args: &JointArguments) -> HtsResult<()> {
    let Action::Import(options) = &args.action else {
        return Err(unsupported("a non-import action"));
    };
    args.require_supported(&[
        "genomicsdb-workspace-path",
        #[cfg(feature = "jvm-free")]
        "genomicsdb-update-workspace-path",
        #[cfg(feature = "jvm-free")]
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
        #[cfg(feature = "jvm-free")]
        "exclude-intervals",
        #[cfg(feature = "jvm-free")]
        "interval-set-rule",
        #[cfg(feature = "jvm-free")]
        "interval-padding",
        #[cfg(feature = "jvm-free")]
        "interval-exclusion-padding",
        #[cfg(feature = "jvm-free")]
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

    // Export and incremental import share --genomicsdb-update-workspace-path.
    // Never route an update through the new-workspace importer.
    if options.incremental && !options.get_intervals_from_existing_workspace {
        return Err(unsupported("--genomicsdb-update-workspace-path"));
    }
    #[cfg(feature = "jvm-free")]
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
    if [
        Some(workspace),
        args.get("sample-name-map"),
        args.get("header"),
        #[cfg(not(feature = "jvm-free"))]
        args.get("tmp-dir"),
    ]
    .into_iter()
    .flatten()
    .any(|path| path.contains(':'))
    {
        return Err(unsupported("URI paths"));
    }
    #[cfg(not(feature = "jvm-free"))]
    let temp = args.get("tmp-dir").map(std::path::PathBuf::from);
    #[cfg(not(feature = "jvm-free"))]
    if let Some(path) = &temp {
        std::fs::create_dir_all(path).map_err(input_error)?;
    }
    let inputs = match args.get("sample-name-map") {
        Some(path) => Source::SampleNameMap {
            path: Path::new(path),
            header: args.get("header"),
        },
        None => Source::Variants(args.values("variant")),
    };
    #[cfg(feature = "jvm-free")]
    if options.get_intervals_from_existing_workspace {
        check_genomicsdb_tmp(temp.as_deref())?;
        return interval_list::run(args, Path::new(workspace), inputs, options.bypass_feature_reader);
    }
    let mappings = initialize_mappings(
        inputs,
        options.bypass_feature_reader,
        command_line::get_default_tool_vcf_header_lines(args, options)?,
    )
    .map_err(input_error)?;
    let dictionary = mappings.dictionary.as_slice();
    let intervals = initialize_intervals(args, dictionary, options.merge_input_intervals)?;
    let opened = gatk_tool_native::open_input_headers(args)?;
    // An override supplies both the merged header and the sole registered
    // feature dictionary. Ordinary -V arguments are handled by the importer.
    let features: Vec<_> = args.get("header").map(|_| dictionary).into_iter().collect();
    opened.validate_sequence_dictionaries(Some(dictionary), &features)?;
    #[cfg(feature = "jvm-free")]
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
