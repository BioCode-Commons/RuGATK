//! JVM-free entry point for local reference FASTA traversal.
#![allow(non_snake_case)]
use super::CountBasesInReference;
use crate::{
    command_line_program_native::withVerbosity,
    failure::{Failure, HtsResult},
    genome_loc_sorted_set_native::createSetFromSequenceDictionary,
    main_program::ToolUsage,
    queryname_sam::{run_with_usage, scalarGATKPath},
    reference_walker_native::{traverseWithIntervals, ReferenceWalker},
    required_interval_argument_collection::ReadIntervalOptions,
    variant_walker::native::{report, user},
};
use ruhtsjdk::htsjdk::io::{HtsPath, IOPath};
use rupicard_barclay::argparser::command_line_argument_parser::ArgumentSpec as Spec;
use std::{ffi::OsStr, process::ExitCode};

const OPTIONS: &[Spec<'static>] = &[
    Spec::new("reference", "R", false, false).taggable(),
    Spec::new("output", "O", false, false).taggable(),
    Spec::new("intervals", "L", false, true).suppress_file_expansion(),
    Spec::new("exclude-intervals", "XL", false, true).suppress_file_expansion(),
    Spec::new("interval-set-rule", "isr", false, false),
    Spec::new("interval-merging-rule", "imr", false, false),
    Spec::new("interval-padding", "ip", false, false),
    Spec::new("interval-exclusion-padding", "ixp", false, false),
    Spec::new("tmp-dir", "", false, false).taggable(),
    Spec::new("gatk-config-file", "", false, false),
    Spec::new("QUIET", "", true, false),
    Spec::new("verbosity", "", false, false),
    Spec::new("use-jdk-deflater", "jdk-deflater", true, false),
    Spec::new("use-jdk-inflater", "jdk-inflater", true, false),
];

impl ReferenceWalker for CountBasesInReference<'_> {
    fn apply(&mut self, _contig: &str, _start: i32, bases: &[u8]) -> HtsResult<()> {
        CountBasesInReference::apply(self, bases)
    }

    fn onTraversalSuccess(&mut self) -> HtsResult<()> {
        let text = self.counts_text();
        if let Some(path) = self.output {
            // OptionalTextOutputArgumentCollection.print truncates the file
            // before writing. Only print to stdout once this write succeeds.
            let output = HtsPath::new(path).map_err(user)?;
            std::fs::write(output.toPath().map_err(user)?, &text).map_err(|_| user(path))?;
        }
        print!("{text}");
        Ok(())
    }
}

fn instanceMain(args: &[impl AsRef<OsStr>]) -> HtsResult<()> {
    let usage = ToolUsage::CountBasesInReference;
    run_with_usage(
        args, OPTIONS, crate::gkl_bgzf::Level::Writer, Some(usage),
        |parsed| {
            let options = ReadIntervalOptions::bind(parsed)
                .inspect_err(|_| usage.print_parse_error_usage())?;
            // The release validates the required reference after plugin binding.
            if scalarGATKPath(parsed, "reference").is_none() {
                let error = Failure(1, "Argument reference was missing: Argument 'reference' is required".into());
                usage.print_read_interval_error_usage(parsed, &error);
                return Err(error);
            }
            Ok(options)
        },
        |parsed, _, options| withVerbosity(parsed.get("verbosity"), || {
            let path = parsed.get("reference").expect("validated reference");
            let mut tool = CountBasesInReference {
                baseCounts: [0; 256],
                output: scalarGATKPath(parsed, "output"),
            };
            traverseWithIntervals(path, &mut tool, |dictionary| {
                if parsed.values("intervals").is_empty() && parsed.values("exclude-intervals").is_empty() {
                    return createSetFromSequenceDictionary(dictionary);
                }
                options.resolve(parsed, dictionary)
                    .map(|(ranges, _)| ranges)
                    .inspect_err(|error| usage.print_read_interval_error_usage(parsed, error))
            })?;
            println!("Tool returned:\n0");
            Ok(())
        }),
    )
}

pub fn run(args: &[String]) -> Result<(), String> {
    instanceMain(args).map_err(|e| e.to_string())
}

pub fn run_cli(args: &[String]) -> ExitCode {
    run_os(args)
}

pub fn run_os(args: &[impl AsRef<OsStr>]) -> ExitCode {
    report(instanceMain(args))
}
