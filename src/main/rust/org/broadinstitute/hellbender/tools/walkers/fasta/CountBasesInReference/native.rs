//! JVM-free entry point for local reference FASTA traversal.
#![allow(non_snake_case)]
use super::CountBasesInReference;
use crate::{
    failure::HtsResult,
    interval_argument_collection_native::IntervalArgumentCollection,
    reference_walker_native::{scalar, traverse, ReferenceWalker},
    variant_walker::native::{arguments, report, user},
};
use ruhtsjdk::htsjdk::io::{HtsPath, IOPath};
use std::{ffi::OsStr, process::ExitCode};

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
    let (mut reference, mut output) = (None, None);
    let mut intervals = IntervalArgumentCollection::default();
    intervals.intervalStrings = arguments(args, |name, value| match name {
        "R" | "reference" => scalar(&mut reference, "R/reference", value),
        "O" | "output" => scalar(&mut output, "O/output", value),
        _ => intervals.argument(name, value),
    })?;
    let path =
        reference.ok_or("Argument reference was missing: Argument 'reference' is required")?;
    let mut tool = CountBasesInReference {
        baseCounts: [0; 256],
        output,
    };
    traverse(path, &intervals, &mut tool)?;
    println!("Tool returned:\n0");
    Ok(())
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
