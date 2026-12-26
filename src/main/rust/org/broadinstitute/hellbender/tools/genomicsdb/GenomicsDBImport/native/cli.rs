//! Direct GenomicsDBImport for a new, local, indexed gVCF workspace.
//! Resolve capabilities before opening inputs. Once an import starts its
//! failure is final, including failures after individual partitions finish.
use crate::{
    failure::{Failure, HtsResult},
    gatk_tool_native,
    genomicsdb_import_native::metadata::{initialize_mappings, ImportFiles, Source},
    joint_arguments::{Action, JointArguments},
    simple_interval::SimpleInterval,
};
use std::{collections::HashMap, fmt::Display, io, path::Path};

#[path = "command_line.rs"]
pub(crate) mod command_line;

fn unsupported(reason: &str) -> Failure {
    Failure(
        69,
        format!("Native GenomicsDBImport cannot yet honor {reason}"),
    )
}

fn input_error(reason: impl Display) -> Failure {
    Failure(2, reason.to_string())
}

/// GenomicsDBImport.initializeIntervals and transformTraversalIntervals.
/// The default GATK interval set rule is UNION and its merging rule ALL.
/// --merge-input-intervals additionally spans gaps within a single contig.
pub(crate) fn initialize_intervals(
    specs: &[String],
    dictionary: &[(String, i32)],
    span: bool,
) -> HtsResult<Vec<(String, i32, i32)>> {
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
        args.get("tmp-dir"),
    ]
    .into_iter()
    .flatten()
    .any(|path| path.contains(':'))
    {
        return Err(unsupported("URI paths"));
    }
    if let Some(path) = args.get("tmp-dir") {
        std::fs::create_dir_all(path).map_err(input_error)?;
    }
    let inputs = match args.get("sample-name-map") {
        Some(path) => Source::SampleNameMap {
            path: Path::new(path),
            header: args.get("header"),
        },
        None => Source::Variants(args.values("variant")),
    };
    let mappings = initialize_mappings(
        inputs,
        options.bypass_feature_reader,
        command_line::get_default_tool_vcf_header_lines(args, options)?,
    )
    .map_err(input_error)?;
    let dictionary = mappings.dictionary.as_slice();
    let intervals = initialize_intervals(
        args.values("intervals"),
        dictionary,
        options.merge_input_intervals,
    )?;
    let opened = gatk_tool_native::open_input_headers(args)?;
    // An override supplies both the merged header and the sole registered
    // feature dictionary. Ordinary -V arguments are handled by the importer.
    let features: Vec<_> = args.get("header").map(|_| dictionary).into_iter().collect();
    opened.validate_sequence_dictionaries(Some(dictionary), &features)?;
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
    let tmpdir = std::env::temp_dir();
    let reader_tmpdir = (!options.bypass_feature_reader)
        .then(|| args.get("tmp-dir").map_or(tmpdir.as_path(), Path::new));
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
