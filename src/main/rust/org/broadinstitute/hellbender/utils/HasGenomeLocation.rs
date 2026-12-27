//! A genomic location borrowed from the object that supplies it.
#![allow(non_snake_case)]
use crate::simple_interval::Locatable;

pub trait HasGenomeLocation {
    type Location: Locatable + ?Sized;

    fn getLocation(&self) -> &Self::Location;
}
