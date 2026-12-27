//! Change in mapping orientation between consecutive alignments.
#![allow(non_camel_case_types)]

#[derive(Clone, Copy, Debug, PartialEq, Eq)]
pub enum StrandSwitch {
    NO_SWITCH,
    FORWARD_TO_REVERSE,
    REVERSE_TO_FORWARD,
}
