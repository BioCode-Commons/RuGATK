//! Typed variants for one query-name group in a local Spark partition.
#![allow(non_snake_case)]
#[path = "EmptyFragment.rs"]
mod empty_fragment;
#[path = "PairedEnds.rs"]
mod ends;
#[path = "FlowModeFragment.rs"]
mod flow_fragment;
pub(crate) use flow_fragment::FlowModeFragment;
#[path = "Fragment.rs"]
mod fragment;
#[path = "TransientFieldPhysicalLocation.rs"]
mod location;
#[path = "Pair.rs"]
mod pair;
#[path = "Passthrough.rs"]
mod passthrough;
pub use crate::reads_key::KeyForFragment;
pub(crate) use empty_fragment::EmptyFragment;
pub(crate) use ends::PairedEnds;
pub(crate) use fragment::Fragment;
pub(crate) use location::TransientFieldPhysicalLocation;
pub(crate) use pair::Pair;
pub use passthrough::Passthrough;

#[allow(non_camel_case_types)]
#[derive(Clone, Copy, Debug, PartialEq, Eq)]
pub enum Type {
    FRAGMENT,
    PAIR,
    PASSTHROUGH,
    EMPTY_FRAGMENT,
}

pub(crate) enum MarkDuplicatesSparkRecord<'a> {
    EmptyFragment(EmptyFragment),
    Fragment(Fragment<'a>),
    FlowModeFragment(KeyForFragment, FlowModeFragment<'a>),
    Pair(Pair<'a>),
    Passthrough(Passthrough<'a>),
}

impl<'a> MarkDuplicatesSparkRecord<'a> {
    pub(crate) fn getPassthrough(name: &'a str, partitionIndex: usize) -> Self {
        Self::Passthrough(Passthrough::new(name, partitionIndex))
    }
}
