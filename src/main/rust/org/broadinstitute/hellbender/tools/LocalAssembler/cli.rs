//! LocalAssembler command binding, traversal and output lifecycle.
use super::{
    assembly::Assembly,
    graph::{mark_cycles_with, write_with_cycles},
    identity::{Identities, ReaderProfile},
    paths, reads, WalkOptions, WalkOutput,
};
use crate::{
    failure::{Failure, HtsResult},
    flow_based_argument_collection_native::{integerArg, non_nullable},
    gatk_path::GATKPath,
    main_program::ToolUsage,
    queryname_sam::{withCommandLineStartup, withParsedArguments},
    read_walker_native::{
        sam::{sam_specs, ReadToolOptions},
        SEQUENCE_DICTIONARY,
    },
};
use rupicard_barclay::argparser::command_line_argument_parser::{
    ArgumentSpec as Spec, ParsedArguments,
};
use rupicard_jdk::java::lang::{integer::parseInt, j_str::JStr};
use std::{ffi::OsString, process::ExitCode};

const USAGE: ToolUsage = ToolUsage::LocalAssembler;

fn specs() -> Vec<Spec<'static>> {
    let mut options = sam_specs(
        false,
        &[
            SEQUENCE_DICTIONARY,
            Spec::new("gatk-config-file", "", false, false),
            Spec::new("help", "h", true, true),
            Spec::new("pair-padding", "pp", false, false),
            Spec::new("gfa-file", "", false, false).taggable(),
            Spec::new("fasta-file", "", false, false).taggable(),
            Spec::new("q-min", "", false, false),
            Spec::new("min-thin-observations", "", false, false),
            Spec::new("min-gapfill-count", "", false, false),
            Spec::new("too-many-traversals", "", false, false),
            Spec::new("too-many-scaffolds", "", false, false),
            Spec::new("min-sv-size", "", false, false),
            Spec::new("no-scaffolding", "", true, false),
        ],
    );
    options.retain(|field| field.name != "output");
    options.insert(0, Spec::new("assembly-name", "", false, false).required());
    ReadToolOptions::extend_inherited(&mut options);
    for spec in &mut options {
        if spec.name == "intervals" {
            spec.required = true;
        }
        if matches!(spec.name, "input" | "read-index" | "reference" | "tmp-dir") {
            spec.taggable = true;
        }
        ReadToolOptions::preserve_flag_alias(spec);
    }
    options
}

struct Arguments {
    reader: ReadToolOptions,
    pair_padding: i32,
    q_min: i8,
    min_thin: i32,
    min_gapfill: i32,
    walk: WalkOptions,
}

fn bind(args: &ParsedArguments<'_>) -> HtsResult<Arguments> {
    let q_min=match args.get("q-min") {
  None=>25,
  Some("null")=>return Err(non_nullable("q-min")),
  Some(raw)=>parseInt(&JStr::from(raw)).ok().and_then(|n|i8::try_from(n).ok()).ok_or_else(||Failure(1,format!("Argument q-min has a bad value: {raw}. Failure constructing 'Byte' from the string '{raw}'.")))?,
 };
    let defaults = WalkOptions::default();
    let walk = WalkOptions {
        too_many_traversals: integerArg(args, "too-many-traversals", defaults.too_many_traversals)?,
        too_many_scaffolds: integerArg(args, "too-many-scaffolds", defaults.too_many_scaffolds)?,
        min_sv_size: integerArg(args, "min-sv-size", defaults.min_sv_size)?,
        no_scaffolding: match args.get("no-scaffolding") {
            Some("null") => return Err(non_nullable("no-scaffolding")),
            value => value == Some("true"),
        },
    };
    let pair_padding = integerArg(args, "pair-padding", 1000).map_err(|e| {
        if args.get("pair-padding") == Some("null") {
            non_nullable("pp/pair-padding")
        } else {
            e
        }
    })?;
    let min_thin = integerArg(args, "min-thin-observations", 4)?;
    let min_gapfill = integerArg(args, "min-gapfill-count", 3)?;
    for name in ["gfa-file", "fasta-file"] {
        GATKPath::fromArguments(args, name)?;
    }
    let reader = ReadToolOptions::bind_with_defaults(
        args,
        &[
            "WellformedReadFilter",
            "PrimaryLineReadFilter",
            "NotDuplicateReadFilter",
        ],
    )?;
    Ok(Arguments {
        reader,
        pair_padding,
        q_min,
        min_thin,
        min_gapfill,
        walk,
    })
}

pub(crate) fn validate_args(raw: &[String]) -> HtsResult<bool> {
    let mut valid = false;
    withParsedArguments(raw, &specs(), Some(USAGE), |args| {
        bind(args)?;
        crate::logging_utils::bindVerbosity(args.get("verbosity"))?;
        valid = true;
        Ok(())
    })?;
    Ok(valid)
}

fn execute(args: &ParsedArguments<'_>, options: Arguments) -> HtsResult<()> {
    let name = args.get("assembly-name").ok_or_else(|| {
        Failure(
            1,
            "Argument assembly-name was missing: Argument 'assembly-name' is required".into(),
        )
    })?;
    let reads::ReadBatch {
        reads,
        region_size,
        multiple_intervals,
        processed,
        cram,
    } = reads::collect(args, options.reader, options.pair_padding)?;
    let path = |key: &str, ext: &str| -> HtsResult<GATKPath<'_>> {
        match GATKPath::fromArguments(args, key)? {
            Some(given) => Ok(given),
            None => GATKPath::new(&format!("{name}.{ext}.gz")),
        }
    };
    let gfa = path("gfa-file", "gfa")?;
    let fasta = path("fasta-file", "fa")?;
    let mut assembly = Assembly::new(region_size)?;
    assembly.kmerizeReads(&reads, options.q_min)?;
    let inputs = args.values("input");
    let interval_file = |ext: &str| {
        args.values("intervals")
            .iter()
            .chain(args.values("exclude-intervals").iter())
            .any(|name| name.to_ascii_lowercase().ends_with(ext))
    };
    let reader = ReaderProfile {
        reference: crate::queryname_sam::scalarGATKPath(args, "reference").is_some(),
        merged: inputs.len() > 1,
        cram,
        explicit_index: !args.values("read-index").is_empty(),
        bed: interval_file(".bed"),
        interval_list: interval_file(".interval_list"),
        default_filters: args.get("disable-tool-default-read-filters") != Some("true"),
    };
    let mut ids = Identities::new(reader, processed, multiple_intervals);
    let (mut graph, mut order) = assembly.createAssembly(options.min_thin, &mut ids)?;
    let (filled, gap_seen) = paths::fillGaps(&graph, &reads, options.min_gapfill, &mut assembly)?;
    ids.after_first_assembly(gap_seen);
    if filled {
        ids.rebuild();
        (graph, order) = assembly.createAssembly(options.min_thin, &mut ids)?;
    }
    drop(assembly);
    let cycles = mark_cycles_with(&graph, |x| {
        ids.get(x);
    })
    .map_err(|e| Failure(3, e.to_string()))?;
    let paths = paths::pathReads(&graph, &reads)?;
    // Transit pairs are the first users of some reverse-complement objects.
    let mut transits_started = false;
    for path in &paths {
        for w in path.windows(3) {
            if let [Some(_), Some(x), Some(_)] = w {
                ids.transit(*x, !transits_started);
                transits_started = true;
            }
        }
    }
    ids.before_traversal();
    let ids = std::cell::RefCell::new(ids);
    let result = write_with_cycles(
        &graph,
        &order,
        &paths,
        &|id| ids.borrow_mut().get(id),
        &gfa,
        &fasta,
        Some(name),
        options.walk,
        cycles,
        &|event| ids.borrow_mut().on_walk(event),
    )?;
    match result {
        WalkOutput::ContigFallback => eprintln!(
            "Assembly too complex to traverse.  Writing contigs as traversals to fasta-file"
        ),
        WalkOutput::ScaffoldFallback => {
            eprintln!("Assembly too complex for scaffolding. Writing traversals to fasta-file")
        }
        _ => {}
    }
    Ok(())
}

pub(crate) fn run_os(raw: &[OsString]) -> ExitCode {
    crate::variant_walker::native::report(withParsedArguments(raw, &specs(), Some(USAGE), |args| {
        let opts = bind(args).inspect_err(|e| ReadToolOptions::binding_error(args, USAGE, e))?;
        let verbosity = crate::logging_utils::bindVerbosity(args.get("verbosity"))?;
        crate::logging_utils::withBoundVerbosity(verbosity, || {
            let _inflater = rupicard_core::helpers::hts_records::native_inflater(
                args.get("use-jdk-inflater") == Some("true"),
            )
            .map_err(|e| Failure(3, e.to_string()))?;
            withCommandLineStartup(args, crate::gkl_bgzf::Level::Launcher, Some(USAGE), |_| {
                execute(args, opts)
            })
        })
    }))
}
