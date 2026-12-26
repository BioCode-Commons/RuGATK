//! CountVariants.java, local indexed or whole-file traversal.
#![allow(non_snake_case)]
use crate::interval_argument_collection_native::IntervalArgumentCollection;
use crate::{
    failure::HtsResult,
    variant_walker::native::{arguments, report, set_once, traverse, user},
};
use std::{ffi::OsStr, process::ExitCode};

#[derive(Default)]
struct CountVariants {
    count: i64,
}

impl CountVariants {
    fn apply(&mut self) {
        self.count = self.count.wrapping_add(1);
    }

    fn onTraversalSuccess(&self, output: Option<&str>) -> HtsResult<i64> {
        if let Some(path) = output {
            // OptionalTextOutputArgumentCollection.print, not println.
            std::fs::write(path, self.count.to_string()).map_err(|_| user(path))?;
        }
        Ok(self.count)
    }
}

fn execute(args: &[impl AsRef<OsStr>]) -> HtsResult<()> {
    let (mut variant, mut output, mut reference) = (None, None, None);
    let mut collection = IntervalArgumentCollection::default();
    let intervals = arguments(args, |name, value| match name {
        "V" | "variant" => set_once(&mut variant, name, value),
        "O" | "output" => set_once(&mut output, name, value),
        "R" | "reference" => set_once(&mut reference, name, value),
        _ => collection.argument(name, value),
    })?;
    collection.intervalStrings = intervals;
    let mut tool = CountVariants::default();
    let input = variant.ok_or("Argument variant was missing")?;
    traverse(input, &collection, reference, |_| {
        tool.apply();
        Ok(())
    })?;
    let count = tool.onTraversalSuccess(output)?;
    println!("Tool returned:\n{count}");
    Ok(())
}

pub fn run(args: &[String]) -> Result<(), String> {
    execute(args).map_err(|e| e.to_string())
}

pub fn run_cli_os(args: &[impl AsRef<OsStr>]) -> ExitCode {
    report(execute(args))
}
