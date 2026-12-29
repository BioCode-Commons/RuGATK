//! Insertion-order list with the original HTSJDK equality and reference status.
#![allow(non_snake_case)]

use crate::{
    allele_list::{invalid, AlleleList, AlleleRef},
    failure::{Failure, HtsResult},
    indexed_set::InlineIndexedSet,
    sample_list::{SampleListError, NULL_OBJECT},
};

pub struct IndexedAlleleList {
    alleles: InlineIndexedSet<AlleleRef>,
}

fn invalidInput(error: SampleListError) -> Failure {
    match error {
        SampleListError::IllegalArgumentException(message) => invalid(message),
        _ => unreachable!("indexed set validation uses IllegalArgumentException"),
    }
}

impl IndexedAlleleList {
    pub fn new() -> Self {
        Self { alleles: InlineIndexedSet::new(0).expect("zero is a valid capacity") }
    }

    pub fn fromArray(alleles: Option<&[Option<AlleleRef>]>) -> HtsResult<Self> {
        Ok(Self { alleles: InlineIndexedSet::fromArray(alleles).map_err(invalidInput)? })
    }

    pub fn fromCollection(alleles: Option<&[Option<AlleleRef>]>) -> HtsResult<Self> {
        Ok(Self { alleles: InlineIndexedSet::fromCollection(alleles).map_err(invalidInput)? })
    }

    pub fn indexOfAlleleChecked(&self, allele: Option<&AlleleRef>) -> HtsResult<i32> {
        self.indexOfAllele(allele.ok_or_else(|| invalid(NULL_OBJECT))?)
    }
}

impl Default for IndexedAlleleList {
    fn default() -> Self { Self::new() }
}

impl AlleleList for IndexedAlleleList {
    fn asListOfAlleles(&self) -> &[AlleleRef] {
        self.alleles.asList()
    }

    fn indexOfAllele(&self, allele: &AlleleRef) -> HtsResult<i32> {
        self.alleles.indexOf(Some(allele)).map_err(invalidInput)
    }

    fn getAllele(&self, index: i32) -> HtsResult<&AlleleRef> {
        self.alleles.get(index).map_err(invalidInput)
    }
}
