//! Names used by the dbSNP site filter.
#![allow(non_camel_case_types)]

#[derive(Clone, Copy, Debug, PartialEq, Eq)]
pub enum DbSnpVariantType {
    SNP,
    insertion,
    deletion,
}
