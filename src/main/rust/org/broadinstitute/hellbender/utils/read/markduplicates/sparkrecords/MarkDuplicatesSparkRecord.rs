//! Typed variants for one query-name group in a local Spark partition.
#![allow(non_snake_case)]
#[path = "EmptyFragment.rs"]
mod empty_fragment;
#[path = "PairedEnds.rs"]
mod ends;
#[path = "Fragment.rs"]
mod fragment;
#[path = "TransientFieldPhysicalLocation.rs"]
mod location;
#[path = "Pair.rs"]
mod pair;
pub(crate) use empty_fragment::EmptyFragment;
pub(crate) use ends::PairedEnds;
pub(crate) use fragment::Fragment;
pub(crate) use location::TransientFieldPhysicalLocation;
pub(crate) use pair::Pair;

pub(crate) enum MarkDuplicatesSparkRecord<'a> {
    EmptyFragment(EmptyFragment),
    Fragment(Fragment<'a>),
    Pair(Pair<'a>),
    Passthrough(&'a str),
}
