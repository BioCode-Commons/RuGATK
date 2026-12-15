//! First occurrence order with HTSJDK Allele equality.
#![allow(non_snake_case)]
use crate::{
    allele_list::{invalid, AlleleList},
    instance_method::invoke,
    reference_types::HtsResult,
};
use jni::{
    objects::{GlobalRef, JObject},
    JNIEnv,
};

#[derive(Default)]
pub struct IndexedAlleleList {
    alleles: Vec<GlobalRef>,
}
impl IndexedAlleleList {
    pub fn new() -> Self {
        Self::default()
    }
    pub fn fromArray(env: &mut JNIEnv, values: &[GlobalRef]) -> HtsResult<Self> {
        let mut result = Self::new();
        for a in values {
            if a.as_obj().is_null() {
                return Err(invalid(format!(
                    "null element not allowed: index == {}",
                    result.numberOfAlleles()
                )));
            }
            if !result.containsAllele(env, a.as_obj())? {
                result.alleles.push(a.clone());
            }
        }
        Ok(result)
    }
    pub fn fromCollection(env: &mut JNIEnv, alleles: &JObject) -> HtsResult<Self> {
        if alleles.is_null() {
            return Err(invalid("input values cannot be null"));
        }
        env.with_local_frame(8, |env| -> HtsResult<Self> {
            let it = invoke!(env, alleles, "iterator", "()Ljava/util/Iterator;", &[])?.l()?;
            let mut result = Self::new();
            while invoke!(env, &it, "hasNext", "()Z", &[])?.z()? {
                let a = invoke!(env, &it, "next", "()Ljava/lang/Object;", &[])?.l()?;
                let a = env.auto_local(a);
                if a.is_null() {
                    return Err(invalid("values can't contain nulls"));
                }
                if !result.containsAllele(env, &a)? {
                    result.alleles.push(env.new_global_ref(&*a)?);
                }
            }
            Ok(result)
        })
    }
}
impl AlleleList for IndexedAlleleList {
    fn asListOfAlleles(&self) -> &[GlobalRef] {
        &self.alleles
    }
}
