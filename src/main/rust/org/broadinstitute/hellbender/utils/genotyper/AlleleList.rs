//! Ordered HTSJDK alleles. Retain reference status in equals and index lookups.
#![allow(non_snake_case)]
use crate::{
    allele_list_permutation::AlleleListPermutation,
    failure::{Failure, HtsResult},
    permutation::Permutation,
};

pub use ruhtsjdk::htsjdk::variant::variantcontext::Allele as AlleleRef;

pub(crate) fn invalid(msg: impl std::fmt::Display) -> Failure {
    Failure(3, format!("java.lang.IllegalArgumentException: {msg}"))
}
pub(crate) fn checked(index: i32, length: usize) -> HtsResult<usize> {
    if index < 0 {
        return Err(invalid(format!("the index cannot be negative: {index}")));
    }
    if index as usize >= length {
        return Err(invalid(format!(
            "the index points past the last element of the collection or array: {index} > {}",
            length as i32 - 1
        )));
    }
    Ok(index as usize)
}

// ActualPermutation reads the mapping arrays directly, without Utils.validIndex.
fn arrayEntry<T: Copy>(array: &[T], index: i32) -> HtsResult<T> {
    array.get(index as usize).copied().ok_or_else(|| {
        Failure(3, format!(
            "java.lang.ArrayIndexOutOfBoundsException: Index {index} out of bounds for length {}",
            array.len()
        ))
    })
}

/// As in AlleleList.equals, order and reference status both participate.
pub fn equals(first: Option<&dyn AlleleList>, second: Option<&dyn AlleleList>) -> HtsResult<bool> {
    let (Some(first), Some(second)) = (first, second) else {
        return Err(invalid("no null list allowed"));
    };
    let count = first.numberOfAlleles();
    if count != second.numberOfAlleles() {
        return Ok(false);
    }
    for i in 0..count {
        if first.getAllele(i)? != second.getAllele(i)? {
            return Ok(false);
        }
    }
    Ok(true)
}

pub trait AlleleList {
    fn asListOfAlleles(&self) -> &[AlleleRef];
    fn numberOfAlleles(&self) -> i32 {
        self.asListOfAlleles().len() as i32
    }
    fn getAllele(&self, index: i32) -> HtsResult<&AlleleRef> {
        let list = self.asListOfAlleles();
        Ok(&list[checked(index, list.len())?])
    }

    fn indexOfAllele(&self, allele: &AlleleRef) -> HtsResult<i32> {
        Ok(self
            .asListOfAlleles()
            .iter()
            .position(|a| a == allele)
            .map_or(-1, |i| i as i32))
    }
    fn containsAllele(&self, allele: &AlleleRef) -> HtsResult<bool> {
        Ok(self.indexOfAllele(allele)? >= 0)
    }
    fn indexOfReference(&self) -> HtsResult<i32> {
        Ok(self
            .asListOfAlleles()
            .iter()
            .position(AlleleRef::isReference)
            .map_or(-1, |i| i as i32))
    }
    fn permutationChecked<'a>(
        &'a self,
        target: Option<&'a [AlleleRef]>,
    ) -> HtsResult<Mapping<'a>> {
        self.permutation(target.ok_or_else(|| invalid("no null list allowed"))?)
    }
    fn permutation<'a>(
        &'a self,
        target: &'a [AlleleRef],
    ) -> HtsResult<Mapping<'a>> {
        let from = self.asListOfAlleles();
        let same = from == target;
        if same {
            return Ok(Mapping::NonPermutation(from));
        }
        let mismatch =
            || invalid("target allele list is not a permutation of the original allele list");
        if from.len() < target.len() {
            return Err(mismatch());
        }
        let mut keptFromIndices = vec![false; from.len()];
        let mut fromIndex = Vec::with_capacity(target.len());
        let mut nonPermuted = from.len() == target.len();
        for (i, a) in target.iter().enumerate() {
            let index = self.indexOfAllele(a)?;
            if index < 0 {
                return Err(mismatch());
            }
            keptFromIndices[index as usize] = true;
            fromIndex.push(index);
            nonPermuted &= index as usize == i;
        }
        Ok(Mapping::ActualPermutation {
            from,
            to: target,
            fromIndex,
            keptFromIndices,
            nonPermuted,
        })
    }
}
impl AlleleList for [AlleleRef] {
    fn asListOfAlleles(&self) -> &[AlleleRef] {
        self
    }
}
pub struct EmptyAlleleList;
impl AlleleList for EmptyAlleleList {
    fn asListOfAlleles(&self) -> &[AlleleRef] {
        &[]
    }
    fn getAllele(&self, _: i32) -> HtsResult<&AlleleRef> {
        Err(invalid("allele index is out of range"))
    }
}
pub fn emptyAlleleList() -> &'static EmptyAlleleList {
    &EmptyAlleleList
}

pub enum Mapping<'a> {
    NonPermutation(&'a [AlleleRef]),
    ActualPermutation {
        from: &'a [AlleleRef],
        to: &'a [AlleleRef],
        fromIndex: Vec<i32>,
        keptFromIndices: Vec<bool>,
        nonPermuted: bool,
    },
}
impl Permutation<AlleleRef> for Mapping<'_> {
    fn isPartial(&self) -> bool {
        self.toSize() != self.fromSize()
    }
    fn isNonPermuted(&self) -> bool {
        match self {
            Self::NonPermutation(_) => true,
            Self::ActualPermutation { nonPermuted, .. } => *nonPermuted,
        }
    }
    fn toIndex(&self, i: i32) -> HtsResult<i32> {
        match self {
            Self::NonPermutation(_) => Ok(i),
            Self::ActualPermutation { from, to, .. } => to.indexOfAllele(from.getAllele(i)?),
        }
    }
    fn fromIndex(&self, i: i32) -> HtsResult<i32> {
        match self {
            Self::NonPermutation(_) => Ok(i),
            Self::ActualPermutation { fromIndex, .. } => arrayEntry(fromIndex, i),
        }
    }
    fn isKept(&self, i: i32) -> HtsResult<bool> {
        match self {
            Self::NonPermutation(_) => Ok(true),
            Self::ActualPermutation {
                keptFromIndices, ..
            } => arrayEntry(keptFromIndices, i),
        }
    }
    fn fromList(&self) -> &[AlleleRef] {
        match self {
            Self::NonPermutation(list) => list,
            Self::ActualPermutation { from, .. } => from,
        }
    }
    fn toList(&self) -> &[AlleleRef] {
        match self {
            Self::NonPermutation(list) => list,
            Self::ActualPermutation { to, .. } => to,
        }
    }
}
impl AlleleList for Mapping<'_> {
    fn asListOfAlleles(&self) -> &[AlleleRef] {
        self.toList()
    }
}
impl AlleleListPermutation for Mapping<'_> {}
