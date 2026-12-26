//! SVCluster defaults and its single clustering engine.
#![allow(non_snake_case)]
use crate::{
    failure::{Failure, HtsResult},
    sv_cluster_arguments::SVClusterEngineArgumentsCollection as Params,
    sv_cluster_engine::SVClusterEngine,
    sv_cluster_engine_factory::{createCNVDefragmenter, createCanonical},
    sv_cluster_walker::{run_cluster, Settings},
};
use rupicard_barclay::argparser::command_line_argument_parser::{
    ArgumentSpec as Spec, ParsedArguments,
};
use rupicard_jdk::java::lang::{double, j_str::JStr};
use std::{ffi::OsStr, process::ExitCode};

const PADDING: &str = "defrag-padding-fraction";
const OVERLAP: &str = "defrag-sample-overlap";

pub(crate) fn onTraversalStart(
    args: &ParsedArguments,
    settings: &Settings,
) -> HtsResult<SVClusterEngine> {
    let params = Params::new(args)?;
    let read = |name: &str, default: f64| -> HtsResult<f64> {
        let Some(text) = args.get(name) else {
            return Ok(default);
        };
        double::parseDouble(&JStr::from(text)).map_err(|_|Failure(1,format!("Argument {name} has a bad value: {text}. Failure constructing 'Double' from the string '{text}'.")))
    };
    let padding = read(PADDING, 0.25)?;
    let overlap = read(OVERLAP, 0.8)?;
    Ok(match settings.algorithm {
        Some(kind) => createCanonical(kind, settings.collapser, settings.enableCnv, params),
        None => createCNVDefragmenter(settings.collapser, padding, overlap),
    })
}
pub fn run_os(args: &[impl AsRef<OsStr>]) -> ExitCode {
    let mut options = vec![
        Spec::new(PADDING, "", false, false),
        Spec::new(OVERLAP, "", false, false),
    ];
    options.extend(crate::sv_cluster_arguments::options());
    run_cluster(args, options, false)
}
