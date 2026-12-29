//! The input list, the reference captured at construction and the attribute
//! map are independent. Replacing the map must not change the other two.
#![allow(non_snake_case)]

use crate::{
    failure::{Failure, HtsResult},
    reducible_annotation_data::{reference_error, AlleleList, AttributeMap, ReducibleAnnotationData},
};
use ruhtsjdk::htsjdk::variant::variantcontext::Allele;
use std::rc::Rc;

pub struct AlleleSpecificAnnotationData<T> {
    data: ReducibleAnnotationData<T>,
    alleleList: AlleleList,
    refAllele: Allele,
}

impl<T> AlleleSpecificAnnotationData<T> {
    pub fn new(inputAlleles: Option<AlleleList>, inputData: Option<String>) -> HtsResult<Self> {
        let alleleList = inputAlleles.ok_or_else(|| Failure(3, concat!(
            "java.lang.NullPointerException: Cannot invoke ",
            "\"java.util.List.forEach(java.util.function.Consumer)\" because \"inputAlleles\" is null"
        ).into()))?;
        let map = AttributeMap::hashed();
        let refAllele = {
            let values = alleleList.as_slice();
            for key in values.iter() {
                let _ = map.put(key.as_ref(), None)?;
            }
            Self::checkRefAlleles(&values)?
        };
        Ok(Self {
            data: ReducibleAnnotationData::with_map(inputData, map),
            alleleList: alleleList.unmodifiable(),
            refAllele,
        })
    }

    fn checkRefAlleles(values: &[Option<Allele>]) -> HtsResult<Allele> {
        // Count list entries, not unique map keys. The stream count consumes
        // the entire list, so a later null still takes precedence over duplicates.
        let mut reference = None;
        let mut refCount = 0usize;
        for value in values {
            let allele = value.as_ref()
                .ok_or_else(|| Failure(3, "java.lang.NullPointerException".into()))?;
            if allele.isReference() {
                reference = Some(allele);
                refCount += 1;
            }
        }
        if refCount > 1 {
            return Err(reference_error(true, true));
        }
        reference.cloned().ok_or_else(|| reference_error(false, true))
    }

    pub fn getRawData(&self) -> Option<&str> {
        self.data.getRawData()
    }

    pub fn getAlleles(&self) -> AlleleList {
        self.alleleList.clone()
    }

    pub fn getRefAllele(&self) -> &Allele {
        &self.refAllele
    }

    pub fn hasAttribute(&self, key: Option<&Allele>) -> HtsResult<bool> {
        self.data.hasAttribute(key)
    }

    pub fn getAttribute(&self, key: Option<&Allele>) -> HtsResult<Option<Rc<T>>> {
        self.data.getAttribute(key)
    }

    pub fn putAttribute(&self, key: Option<&Allele>, value: Option<Rc<T>>) -> HtsResult<()> {
        self.data.putAttribute(key, value)
    }

    pub fn setAttributeMap(&mut self, inputMap: Option<AttributeMap<T>>) {
        self.data.setAttributeMap(inputMap);
    }

    pub fn getAttributeMap(&self) -> HtsResult<AttributeMap<T>> {
        self.data.getAttributeMap()
    }

    pub fn validateAllelesList(&self) -> HtsResult<()> {
        self.alleleList.validate()
    }
}
