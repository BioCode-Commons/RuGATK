//! MergeMutectStats.java. Combine the statistics from Mutect2 scatters.
#![allow(non_snake_case)]
use crate::{
    copy_ratio_segment::doubleStreamSum,
    failure::HtsResult,
    mutect_stats_native::MutectStats,
    queryname_sam::{exception, run_cli},
};
use rupicard_barclay::argparser::command_line_argument_parser::{
    ArgumentSpec as Spec, ParsedArguments,
};
use rupicard_jdk::java::{lang::j_str::JStr, util::hash_map::StringValueMap};
use std::{borrow::Cow, collections::HashSet, ffi::OsStr, path::Path, process::ExitCode};

const OPTIONS: &[Spec<'static>] = &[
    Spec::new("stats", "", false, true).required(),
    Spec::new("output", "O", false, false).required(),
    Spec::new("verbosity", "verbosity", false, false),
    Spec::new("QUIET", "", true, false),
    Spec::new("tmp-dir", "", false, false),
    Spec::new("use-jdk-deflater", "jdk-deflater", true, false),
    Spec::new("use-jdk-inflater", "jdk-inflater", true, false),
];

// java.io.File's Unix constructor normalizes separators, preserving dot
// components and symbolic links. Path::eq would also collapse internal dots.
fn fileName(name: &str) -> Cow<'_, str> {
    if !name.contains("//") && (!name.ends_with('/') || name == "/") {
        return Cow::Borrowed(name);
    }
    let mut path = String::with_capacity(name.len());
    for c in name.chars() {
        if c != '/' || !path.ends_with('/') {
            path.push(c);
        }
    }
    if path.len() > 1 && path.ends_with('/') {
        path.pop();
    }
    Cow::Owned(path)
}

fn doWork(args: &ParsedArguments<'_>) -> HtsResult<()> {
    let mut files = HashSet::new();
    let mut keys = StringValueMap::default();
    let mut values = Vec::new();
    for name in args.values("stats") {
        let path = fileName(name);
        if !files.insert(path.clone()) {
            continue;
        }
        for stat in MutectStats::readFromFile(Path::new(path.as_ref()))? {
            let key = Some(JStr::from(stat.statistic.as_str()));
            if !keys.contains(&key) {
                keys.put(key, stat.statistic);
            }
            values.push(stat.value);
        }
    }
    // Unsupported statistics fail after all table reads, in HashMap.entrySet
    // order. The pinned Mutect2 has just one registered aggregation.
    for key in keys.values() {
        if key != "callable" {
            return Err(exception(
                "java.lang.IllegalStateException",
                format!("aggregations list missing key {key}"),
            ));
        }
    }
    let result = (!keys.is_empty()).then(|| MutectStats {
        statistic: "callable".into(),
        value: doubleStreamSum(values.into_iter()),
    });
    let output = fileName(args.get("output").unwrap());
    MutectStats::writeToFile(result.iter(), Path::new(output.as_ref()))?;
    println!("Tool returned:\nSUCCESS");
    Ok(())
}

pub fn run_os(args: &[impl AsRef<OsStr>]) -> ExitCode {
    run_cli(args, OPTIONS, doWork)
}
