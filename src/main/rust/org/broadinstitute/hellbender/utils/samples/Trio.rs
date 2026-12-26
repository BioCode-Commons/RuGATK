//! Parent identifiers are validated before a trio enters the likelihood matrix.
#![allow(non_snake_case)]
use super::Sample;
use crate::{failure::HtsResult, queryname_sam::exception};

pub(crate) struct Trio {
    mother: String,
    father: String,
    child: String,
}
impl Trio {
    pub(crate) fn new(mom: &Sample, dad: &Sample, child: &Sample) -> HtsResult<Self> {
        if child.maternalID.as_ref() != Some(&mom.id) {
            return Err(exception("java.lang.IllegalArgumentException", "incorrect mother"));
        }
        if child.paternalID.as_ref() != Some(&dad.id) {
            return Err(exception("java.lang.IllegalArgumentException", "incorrect father"));
        }
        Ok(Self { mother: mom.id.clone(), father: dad.id.clone(), child: child.id.clone() })
    }
    pub(crate) fn getMaternalID(&self) -> &str { &self.mother }
    pub(crate) fn getPaternalID(&self) -> &str { &self.father }
    pub(crate) fn getChildID(&self) -> &str { &self.child }
}
