//! CountVariants.java, local indexed or whole-file traversal.
#![allow(non_snake_case)]
use crate::{
    command_line_program_native::checkTempDir,
    logging_utils::{bindVerbosity, withBoundVerbosity},
    failure::{Failure, HtsResult},
    gatk_path::GATKPath,
    interval_argument_collection_native::IntervalArgumentCollection,
    optional_reference_input_argument_collection::REFERENCE,
    optional_text_output_argument_collection::{OptionalTextOutputArgumentCollection, OUTPUT},
    queryname_sam::scalarGATKPath,
    read_input_argument_collection::{ReadInputArguments, READ_VALIDATION_STRINGENCY},
    variant_walker::native::{report, traversePaths, RecordProjection},
};
use rupicard_barclay::argparser::command_line_argument_parser::{
    ArgumentSpec as Spec, CommandLineArgumentParser,
};
use std::{ffi::OsStr, process::ExitCode};

const OPTIONS: &[Spec<'static>] = &[
    Spec::new("help", "h", true, true),
    Spec::new("variant", "V", false, false).required().taggable(),
    REFERENCE.taggable(),
    OUTPUT.taggable(),
    Spec::new("tmp-dir", "", false, false).taggable(),
    READ_VALIDATION_STRINGENCY,
    Spec::new("intervals", "L", false, true).suppress_file_expansion(),
    Spec::new("exclude-intervals", "XL", false, true).suppress_file_expansion(),
    Spec::new("interval-set-rule", "isr", false, false),
    Spec::new("interval-merging-rule", "imr", false, false),
    Spec::new("interval-padding", "ip", false, false),
    Spec::new("interval-exclusion-padding", "ixp", false, false),
    Spec::new("seconds-between-progress-updates", "seconds-between-progress-updates", false, false),
    Spec::new("QUIET", "", true, false),
    Spec::new("verbosity", "verbosity", false, false),
];

#[derive(Default)]
struct CountVariants {
    count: i64,
}

impl CountVariants {
    fn apply(&mut self) {
        self.count = self.count.wrapping_add(1);
    }

    fn onTraversalSuccess(&self, output: &OptionalTextOutputArgumentCollection<'_>) -> HtsResult<i64> {
        output.print(self.count)?;
        Ok(self.count)
    }
}

fn execute(args: &[impl AsRef<OsStr>], show_usage: bool) -> HtsResult<()> {
    let raw = args.iter()
        .map(|arg| arg.as_ref().to_str().map(str::to_owned).ok_or("Invalid UTF-8 argument"))
        .collect::<Result<Vec<_>, _>>()?;
    let parsed = CommandLineArgumentParser::new(OPTIONS)
        .parseArguments(&raw)
        .inspect_err(|error| {
            if show_usage {
                crate::main_program::ToolUsage::CountVariants
                    .print_header_argument_error_usage(error.class_name);
            }
        })
        .map_err(|error| Failure(1, error.message))?;
    if crate::main_program::ToolUsage::CountVariants.handle_special_arguments(&parsed)? {
        return Ok(());
    }
    let input = GATKPath::fromArguments(&parsed, "variant")?;
    let reference = GATKPath::fromArguments(&parsed, "reference")?;
    let output = OptionalTextOutputArgumentCollection::fromArguments(&parsed)?;
    let show_error = |_: &Failure| {
        if show_usage {
            crate::main_program::ToolUsage::CountVariants.print_parse_error_usage();
        }
    };
    ReadInputArguments::new(&parsed).inspect_err(show_error)?;
    let seconds = crate::read_walker_native::sam::ReadToolOptions::parse_seconds(&parsed).inspect_err(show_error)?;
    let verbosity = bindVerbosity(parsed.get("verbosity")).inspect_err(show_error)?;
    let mut collection = IntervalArgumentCollection::default();
    collection.intervalStrings = parsed.values("intervals").iter().map(String::as_str).collect();
    for name in [
        "exclude-intervals", "interval-set-rule", "interval-merging-rule",
        "interval-padding", "interval-exclusion-padding",
    ] {
        for value in parsed.values(name) {
            collection.argument(name, value)?;
        }
    }
    crate::command_line_program_native::checkCommandLineHeader(&parsed)?;
    withBoundVerbosity(verbosity, || {
        checkTempDir(scalarGATKPath(&parsed, "tmp-dir"))?;
        let mut tool = CountVariants::default();
        let progress = Some(("variants", seconds));
        traversePaths(
            input.as_ref(), &collection, reference.as_ref(), RecordProjection::Coordinates, progress,
            |_| {
                tool.apply();
                Ok(())
            },
        )?;
        let count = tool.onTraversalSuccess(&output)?;
        println!("Tool returned:\n{count}");
        Ok(())
    })
}

pub fn run(args: &[String]) -> Result<(), String> {
    execute(args, false).map_err(|e| e.to_string())
}

pub fn run_cli_os(args: &[impl AsRef<OsStr>]) -> ExitCode {
    report(execute(args, true))
}
