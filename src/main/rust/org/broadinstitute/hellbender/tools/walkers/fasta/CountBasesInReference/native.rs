//! JVM-free entry point for local reference FASTA traversal.
#![allow(non_snake_case)]
use super::CountBasesInReference;
use crate::{
    failure::HtsResult,
    main_program::ToolUsage,
    optional_text_output_argument_collection::{OptionalTextOutputArgumentCollection, OUTPUT},
    queryname_sam::{withCheckedTempPath, withParsedArguments},
    reference_walker_native::{bindReference, referenceArguments, traverseBound, ReferenceWalker},
    variant_walker::native::report,
};
use rupicard_barclay::argparser::command_line_argument_parser::ArgumentSpec as Spec;
use std::{ffi::OsStr, process::ExitCode, sync::LazyLock};

static ARGUMENTS: LazyLock<Vec<Spec<'static>>> =
    LazyLock::new(|| referenceArguments(&[OUTPUT.taggable()]));

impl ReferenceWalker for CountBasesInReference<'_> {
    fn apply(&mut self, _contig: &str, _start: i32, bases: &[u8]) -> HtsResult<()> {
        CountBasesInReference::apply(self, bases)
    }

    fn onTraversalSuccess(&mut self) -> HtsResult<()> {
        let text = self.counts_text();
        self.output.print(&text)?;
        print!("{text}");
        Ok(())
    }
}

fn instanceMain(args: &[impl AsRef<OsStr>]) -> HtsResult<()> {
    let usage = ToolUsage::CountBasesInReference;
    withParsedArguments(args, &ARGUMENTS, Some(usage), |parsed| {
        let arguments = bindReference(parsed, usage, false, || {
            OptionalTextOutputArgumentCollection::fromArguments(parsed)
        })?;
        arguments.start("CountBasesInReference", |bound, temp| {
            withCheckedTempPath(parsed, crate::gkl_bgzf::Level::Writer, temp, |_| {
                traverseBound(
                    parsed, usage, bound,
                    |output| CountBasesInReference { baseCounts: [0; 256], output },
                    || Ok(()),
                )
            })
        })?;
        println!("Tool returned:\n0");
        Ok(())
    })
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
