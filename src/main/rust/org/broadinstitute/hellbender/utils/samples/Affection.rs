//! Affection.java categorical PED phenotypes.
#![allow(non_camel_case_types)]
#[derive(Clone, Copy, PartialEq, Eq, Debug)]
pub(crate) enum Affection { UNKNOWN, AFFECTED, UNAFFECTED, OTHER }
