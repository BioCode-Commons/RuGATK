//! Explicit CLI parameters for the three pair categories.
#![allow(non_snake_case)]
use crate::{
    apply_bqsr_unique_arguments::integer,
    failure::{Failure, HtsResult},
    sv_clustering_parameters::ClusteringParameters as Params,
};
use rupicard_barclay::argparser::command_line_argument_parser::{
    ArgumentSpec as Spec, ParsedArguments,
};
use rupicard_jdk::java::lang::{double, j_str::JStr};
const GROUPS: [[&str; 4]; 3] = [
    [
        "depth-interval-overlap",
        "depth-size-similarity",
        "depth-breakend-window",
        "depth-sample-overlap",
    ],
    [
        "mixed-interval-overlap",
        "mixed-size-similarity",
        "mixed-breakend-window",
        "mixed-sample-overlap",
    ],
    [
        "pesr-interval-overlap",
        "pesr-size-similarity",
        "pesr-breakend-window",
        "pesr-sample-overlap",
    ],
];
pub(crate) fn options() -> impl Iterator<Item = Spec<'static>> {
    (0..4).flat_map(|i| {
        GROUPS
            .into_iter()
            .map(move |g| Spec::new(g[i], "", false, false))
    })
}
#[derive(Clone, Copy)]
pub(crate) struct SVClusterEngineArgumentsCollection {
    pub(crate) depth: Params,
    pub(crate) mixed: Params,
    pub(crate) pesr: Params,
}
impl SVClusterEngineArgumentsCollection {
    pub(crate) fn uniform(p: Params) -> Self {
        Self {
            depth: p,
            mixed: p,
            pesr: p,
        }
    }
    pub(crate) fn new(args: &ParsedArguments) -> HtsResult<Self> {
        let fraction = |key: &str, default: f64| -> HtsResult<f64> {
            let Some(raw) = args.get(key) else {
                return Ok(default);
            };
            let n=double::parseDouble(&JStr::from(raw)).map_err(|_|Failure(1,format!("Argument {key} has a bad value: {raw}. Failure constructing 'Double' from the string '{raw}'.")))?;
            if n < 0.0 || n > 1.0 {
                return Err(Failure(
                    1,
                    format!("Argument {key} has a bad value: {n:?}. allowed range [0.0, 1.0]."),
                ));
            }
            Ok(n)
        };
        let params = |i: usize, overlap: f64, win: i32| -> HtsResult<Params> {
            let [o, s, w, f] = GROUPS[i];
            let width = args
                .get(w)
                .map(|a| integer(w, a))
                .transpose()?
                .unwrap_or(win);
            if width < 0 {
                return Err(Failure(
                    1,
                    format!("Argument {w} has a bad value: {width}. minimum allowed value 0"),
                ));
            }
            Ok(Params::new(
                fraction(o, overlap)?,
                fraction(s, 0.0)?,
                width,
                fraction(f, 0.0)?,
            ))
        };
        Ok(Self {
            depth: params(0, 0.8, 10_000_000)?,
            mixed: params(1, 0.8, 1000)?,
            pesr: params(2, 0.5, 500)?,
        })
    }
}
