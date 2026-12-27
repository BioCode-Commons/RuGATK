//! Ordered HTSJDK alleles. Retain reference status in equals and index lookups.
#![allow(non_snake_case)]
use crate::{
    allele_list_permutation::AlleleListPermutation,
    failure::{Failure, HtsResult},
    permutation::Permutation,
};
#[cfg(feature = "htsjdk-jni")]
use crate::{instance_method::invoke, sample_list::NULL_OBJECT};
#[cfg(feature = "htsjdk-jni")]
use jni::{objects::JObject, JNIEnv};

#[cfg(feature = "htsjdk-jni")]
pub use jni::objects::GlobalRef as AlleleRef;
#[cfg(feature = "jvm-free")]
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
#[cfg(feature = "htsjdk-jni")]
fn same(env: &mut JNIEnv, a: &JObject, b: &JObject) -> HtsResult<bool> {
    Ok(invoke!(env, a, "equals", "(Ljava/lang/Object;)Z", &[b.into()])?.z()?)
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
    #[cfg(feature = "htsjdk-jni")]
    fn indexOfAllele(&self, env: &mut JNIEnv, allele: &JObject) -> HtsResult<i32> {
        if allele.is_null() {
            return Err(invalid(NULL_OBJECT));
        }
        for (i, a) in self.asListOfAlleles().iter().enumerate() {
            if same(env, allele, a.as_obj())? {
                return Ok(i as i32);
            }
        }
        Ok(-1)
    }
    #[cfg(feature = "htsjdk-jni")]
    fn containsAllele(&self, env: &mut JNIEnv, allele: &JObject) -> HtsResult<bool> {
        Ok(self.indexOfAllele(env, allele)? >= 0)
    }
    #[cfg(feature = "htsjdk-jni")]
    fn indexOfReference(&self, env: &mut JNIEnv) -> HtsResult<i32> {
        for (i, a) in self.asListOfAlleles().iter().enumerate() {
            if invoke!(env, a.as_obj(), "isReference", "()Z", &[])?.z()? {
                return Ok(i as i32);
            }
        }
        Ok(-1)
    }

    #[cfg(feature = "jvm-free")]
    fn indexOfAllele(&self, allele: &AlleleRef) -> HtsResult<i32> {
        Ok(self
            .asListOfAlleles()
            .iter()
            .position(|a| a == allele)
            .map_or(-1, |i| i as i32))
    }
    #[cfg(feature = "jvm-free")]
    fn containsAllele(&self, allele: &AlleleRef) -> HtsResult<bool> {
        Ok(self.indexOfAllele(allele)? >= 0)
    }
    #[cfg(feature = "jvm-free")]
    fn indexOfReference(&self) -> HtsResult<i32> {
        Ok(self
            .asListOfAlleles()
            .iter()
            .position(AlleleRef::isReference)
            .map_or(-1, |i| i as i32))
    }
    fn permutation<'a>(
        &'a self,
        #[cfg(feature = "htsjdk-jni")] env: &mut JNIEnv,
        target: &'a [AlleleRef],
    ) -> HtsResult<Mapping<'a>> {
        let from = self.asListOfAlleles();
        #[cfg(feature = "htsjdk-jni")]
        let same = equals(env, from, target)?;
        #[cfg(feature = "jvm-free")]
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
            #[cfg(feature = "htsjdk-jni")]
            let index = self.indexOfAllele(env, a.as_obj())?;
            #[cfg(feature = "jvm-free")]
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
#[cfg(feature = "htsjdk-jni")]
pub fn equals(env: &mut JNIEnv, first: &[AlleleRef], second: &[AlleleRef]) -> HtsResult<bool> {
    if first.len() != second.len() {
        return Ok(false);
    }
    for (i, (a, b)) in first.iter().zip(second).enumerate() {
        if a.as_obj().is_null() {
            return Err(invalid(format!(
                "no null samples allowed in sample-lists: first list at {i}"
            )));
        }
        if b.as_obj().is_null() {
            return Err(invalid(format!(
                "no null samples allowed in sample-list: second list at {i}"
            )));
        }
        if !same(env, a.as_obj(), b.as_obj())? {
            return Ok(false);
        }
    }
    Ok(true)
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
#[cfg(feature = "htsjdk-jni")]
pub fn newList(
    env: &mut JNIEnv,
    alleles: &JObject,
) -> HtsResult<crate::indexed_allele_list::IndexedAlleleList> {
    crate::indexed_allele_list::IndexedAlleleList::fromCollection(env, alleles)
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
    fn toIndex(&self, #[cfg(feature = "htsjdk-jni")] env: &mut JNIEnv, i: i32) -> HtsResult<i32> {
        match self {
            Self::NonPermutation(_) => Ok(i),
            Self::ActualPermutation { from, to, .. } => {
                #[cfg(feature = "htsjdk-jni")]
                {
                    to.indexOfAllele(env, from.getAllele(i)?.as_obj())
                }
                #[cfg(feature = "jvm-free")]
                {
                    to.indexOfAllele(from.getAllele(i)?)
                }
            }
        }
    }
    fn fromIndex(&self, i: i32) -> HtsResult<i32> {
        match self {
            Self::NonPermutation(_) => Ok(i),
            Self::ActualPermutation { fromIndex, .. } => {
                Ok(fromIndex[checked(i, fromIndex.len())?])
            }
        }
    }
    fn isKept(&self, i: i32) -> HtsResult<bool> {
        match self {
            Self::NonPermutation(_) => Ok(true),
            Self::ActualPermutation {
                keptFromIndices, ..
            } => Ok(keptFromIndices[checked(i, keptFromIndices.len())?]),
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
