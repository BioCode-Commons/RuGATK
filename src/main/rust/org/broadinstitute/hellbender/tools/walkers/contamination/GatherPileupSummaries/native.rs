//! GatherPileupSummaries.java. Retain the first-row coordinate of each
//! non-empty shard and preserve the original order for ties.
#![allow(non_snake_case)]
use crate::{
    failure::HtsResult,
    pileup_summary_native::PileupSummary,
    queryname_sam::{exception, run_cli},
    reference_utils_native::loadFastaDictionary,
    variant_walker::native::user,
};
use ruhtsjdk::htsjdk::samtools::SAMSequenceDictionary;
use rupicard_barclay::argparser::command_line_argument_parser::{
    ArgumentSpec as Spec, ParsedArguments,
};
use std::{collections::HashMap, ffi::OsStr, path::Path, process::ExitCode};

const OPTIONS: &[Spec<'static>] = &[
    Spec::new("sequence-dictionary", "", false, false).required(),
    Spec::new("I", "", false, true).required(),
    Spec::new("O", "", false, false).required(),
    Spec::new("verbosity", "verbosity", false, false),
    Spec::new("QUIET", "", true, false),
    Spec::new("tmp-dir", "", false, false),
    Spec::new("use-jdk-deflater", "jdk-deflater", true, false),
    Spec::new("use-jdk-inflater", "jdk-inflater", true, false),
];

fn onStartup(raw: &str) -> HtsResult<SAMSequenceDictionary> {
    let path = std::path::absolute(raw).map_err(user)?;
    loadFastaDictionary(path.to_str().ok_or("Invalid UTF-8 path")?).map_err(|e| if e.0 == 3 {
            let class = "java.lang.RuntimeException";
            let detail = e.1.strip_prefix("java.lang.RuntimeException: ").unwrap_or(&e.1);
            exception(class, detail)
        } else { e })
}

fn removeEmptyFiles<'a>(input: &'a [String], dict: &SAMSequenceDictionary)
    -> HtsResult<Vec<(&'a Path, (i32, i32))>> {
    // PileupSummaryComparator uses List.indexOf, so aliases are excluded
    // and an unknown contig compares before every dictionary entry.
    let mut rank = HashMap::new();
    for (i, seq) in dict.getSequences().iter().enumerate() {
        if let Some(name) = seq.getSequenceName() {
            rank.entry(name).or_insert(i as i32);
        }
    }
    let mut nonEmpty = Vec::new();
    for filename in input {
        let path = Path::new(filename);
        if let Some(first) = PileupSummary::readFromFile(path)?.first() {
            let key = (rank.get(first.contig.as_str()).copied().unwrap_or(-1), first.position);
            nonEmpty.push((path, key));
        }
    }
    Ok(nonEmpty)
}

fn doWork(args: &ParsedArguments<'_>) -> HtsResult<()> {
    let dictionary = onStartup(args.get("sequence-dictionary").unwrap())?;
    let mut files = removeEmptyFiles(args.values("I"), &dictionary)?;
    files.sort_by_key(|&(_, key)| key);
    let paths = files.into_iter().map(|(path, _)| path).collect::<Vec<_>>();
    PileupSummary::writeToFile(&paths, Path::new(args.get("O").unwrap()))?;
    println!("Tool returned:\nSuccessfully merged {} samples", paths.len());
    Ok(())
}

pub fn run_os(args: &[impl AsRef<OsStr>]) -> ExitCode {
    run_cli(args, OPTIONS, doWork)
}
