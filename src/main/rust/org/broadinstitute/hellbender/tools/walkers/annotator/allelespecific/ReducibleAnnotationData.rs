//! Raw, uninterpreted text and a map whose null values differ from absent keys.
#![allow(non_snake_case)]

use crate::failure::{Failure, HtsResult};
use ruhtsjdk::htsjdk::variant::variantcontext::Allele;
use rupicard_jdk::java::{
    lang::{object::{JavaEq, JavaHash}, throwable::JdkUnsupported},
    util::{hash_map::HashMap, linked_hash_map::LinkedHashMap},
};
use std::{cell::RefCell, rc::Rc};

struct Key(Allele);

impl JavaHash for Key {
    fn java_hash(&self) -> i32 {
        self.0.hashCode()
    }
}

impl JavaEq for Key {
    fn java_equals(&self, other: &Self) -> bool {
        self.0.equals(&other.0)
    }
}

fn unsupported(error: JdkUnsupported) -> Failure {
    Failure(69, error.to_string())
}

fn require_mutable(read_only: bool) -> HtsResult<()> {
    if read_only {
        Err(Failure(3, "java.lang.UnsupportedOperationException".into()))
    } else {
        Ok(())
    }
}

enum Storage<T> {
    Linked(LinkedHashMap<Option<Key>, Option<Rc<T>>>),
    Hash(HashMap<Option<Key>, Option<Rc<T>>>),
}

/// Cloning the handle retains the identity of the backing map. An unmodifiable
/// handle keeps observing writes through the original, even after a replacement.
pub struct AttributeMap<T> {
    storage: Rc<RefCell<Storage<T>>>,
    read_only: bool,
}

impl<T> Clone for AttributeMap<T> {
    fn clone(&self) -> Self {
        Self { storage: Rc::clone(&self.storage), read_only: self.read_only }
    }
}

impl<T> AttributeMap<T> {
    pub fn linked() -> Self {
        Self::from_storage(Storage::Linked(LinkedHashMap::new()))
    }

    pub fn hashed() -> Self {
        Self::from_storage(Storage::Hash(HashMap::new()))
    }

    fn from_storage(storage: Storage<T>) -> Self {
        Self { storage: Rc::new(RefCell::new(storage)), read_only: false }
    }

    fn unmodifiable(&self) -> Self {
        Self { storage: Rc::clone(&self.storage), read_only: true }
    }

    pub fn size(&self) -> HtsResult<usize> {
        match &*self.storage.borrow() {
            Storage::Linked(map) => Ok(map.size()),
            Storage::Hash(map) => map.size().map_err(unsupported),
        }
    }

    pub fn isEmpty(&self) -> HtsResult<bool> {
        Ok(self.size()? == 0)
    }

    pub fn containsKey(&self, key: Option<&Allele>) -> HtsResult<bool> {
        let key = key.cloned().map(Key);
        match &*self.storage.borrow() {
            Storage::Linked(map) => Ok(map.containsKey(&key)),
            Storage::Hash(map) => map.containsKey(&key).map_err(unsupported),
        }
    }

    pub fn get(&self, key: Option<&Allele>) -> HtsResult<Option<Rc<T>>> {
        self.getOrDefault(key, None)
    }

    /// A present key whose value is null does not select the default.
    pub fn getOrDefault(
        &self,
        key: Option<&Allele>,
        defaultValue: Option<Rc<T>>,
    ) -> HtsResult<Option<Rc<T>>> {
        let key = key.cloned().map(Key);
        let storage = self.storage.borrow();
        let slot = match &*storage {
            Storage::Linked(map) => map.get(&key),
            Storage::Hash(map) => map.get(&key).map_err(unsupported)?,
        };
        Ok(slot.cloned().unwrap_or(defaultValue))
    }

    pub fn put(&self, key: Option<&Allele>, value: Option<Rc<T>>) -> HtsResult<Option<Rc<T>>> {
        require_mutable(self.read_only)?;
        let key = key.cloned().map(Key);
        let old = match &mut *self.storage.borrow_mut() {
            Storage::Linked(map) => map.put(key, value),
            Storage::Hash(map) => map.put(key, value).map_err(unsupported)?,
        };
        Ok(old.flatten())
    }

    pub fn remove(&self, key: Option<&Allele>) -> HtsResult<Option<Rc<T>>> {
        require_mutable(self.read_only)?;
        let key = key.cloned().map(Key);
        let old = match &mut *self.storage.borrow_mut() {
            Storage::Linked(map) => map.remove(&key),
            Storage::Hash(map) => map.remove(&key).map_err(unsupported)?,
        };
        Ok(old.flatten())
    }

    pub fn clear(&self) -> HtsResult<()> {
        require_mutable(self.read_only)?;
        match &mut *self.storage.borrow_mut() {
            Storage::Linked(map) => map.clear(),
            Storage::Hash(map) => map.clear().map_err(unsupported)?,
        }
        Ok(())
    }

    pub fn keySet(&self) -> AttributeKeys<T> {
        AttributeKeys(self.clone())
    }

    /// Materialize a single iteration in the backing map's current order.
    pub fn entries(&self) -> HtsResult<Vec<(Option<Allele>, Option<Rc<T>>)>> {
        let storage = self.storage.borrow();
        let entries = match &*storage {
            Storage::Linked(map) => map.entrySet(),
            Storage::Hash(map) => map.entrySet().map_err(unsupported)?,
        };
        Ok(entries.map(|(k, v)| (k.as_ref().map(|k| k.0.clone()), v.clone())).collect())
    }

    fn keys(&self) -> HtsResult<Vec<Option<Allele>>> {
        let storage = self.storage.borrow();
        let entries = match &*storage {
            Storage::Linked(map) => map.entrySet(),
            Storage::Hash(map) => map.entrySet().map_err(unsupported)?,
        };
        Ok(entries.map(|(k, _)| k.as_ref().map(|k| k.0.clone())).collect())
    }
}

/// Like Map.keySet(), this view follows the map from which it was obtained.
/// A successful removal must also report success for a key mapped to null.
pub struct AttributeKeys<T>(AttributeMap<T>);

impl<T> AttributeKeys<T> {
    pub fn snapshot(&self) -> HtsResult<Vec<Option<Allele>>> {
        self.0.keys()
    }

    pub fn size(&self) -> HtsResult<usize> {
        self.0.size()
    }

    pub fn contains(&self, key: Option<&Allele>) -> HtsResult<bool> {
        self.0.containsKey(key)
    }

    pub fn remove(&self, key: Option<&Allele>) -> HtsResult<bool> {
        require_mutable(self.0.read_only)?;
        if !self.contains(key)? {
            return Ok(false);
        }
        let _ = self.0.remove(key)?;
        Ok(true)
    }

    pub fn clear(&self) -> HtsResult<()> {
        self.0.clear()
    }
}

/// The parent returns an independent ArrayList. The subclass uses a live,
/// unmodifiable view of the caller's list, including its duplicate entries.
#[derive(Clone)]
pub struct AlleleList {
    values: Rc<RefCell<Vec<Option<Allele>>>>,
    read_only: bool,
}

impl AlleleList {
    pub fn new(values: Vec<Option<Allele>>) -> Self {
        Self { values: Rc::new(RefCell::new(values)), read_only: false }
    }

    pub(crate) fn unmodifiable(&self) -> Self {
        Self { values: Rc::clone(&self.values), read_only: true }
    }

    pub fn snapshot(&self) -> Vec<Option<Allele>> {
        self.values.borrow().clone()
    }

    pub fn size(&self) -> usize {
        self.values.borrow().len()
    }

    pub fn isEmpty(&self) -> bool {
        self.values.borrow().is_empty()
    }

    fn checked_index(&self, index: i32) -> HtsResult<usize> {
        let length = self.size();
        if index < 0 || index as usize >= length {
            return Err(Failure(3, format!(
                "java.lang.IndexOutOfBoundsException: Index {index} out of bounds for length {length}"
            )));
        }
        Ok(index as usize)
    }

    pub fn get(&self, index: i32) -> HtsResult<Option<Allele>> {
        let index = self.checked_index(index)?;
        Ok(self.values.borrow()[index].clone())
    }

    pub fn set(&self, index: i32, value: Option<Allele>) -> HtsResult<Option<Allele>> {
        require_mutable(self.read_only)?;
        let index = self.checked_index(index)?;
        Ok(std::mem::replace(&mut self.values.borrow_mut()[index], value))
    }

    pub fn removeAt(&self, index: i32) -> HtsResult<Option<Allele>> {
        require_mutable(self.read_only)?;
        let index = self.checked_index(index)?;
        Ok(self.values.borrow_mut().remove(index))
    }

    pub(crate) fn as_slice(&self) -> std::cell::Ref<'_, [Option<Allele>]> {
        std::cell::Ref::map(self.values.borrow(), Vec::as_slice)
    }

    pub fn add(&self, value: Option<Allele>) -> HtsResult<()> {
        require_mutable(self.read_only)?;
        self.values.borrow_mut().push(value);
        Ok(())
    }

    pub fn clear(&self) -> HtsResult<()> {
        require_mutable(self.read_only)?;
        self.values.borrow_mut().clear();
        Ok(())
    }

    pub(crate) fn validate(&self) -> HtsResult<()> {
        let mut foundRef = false;
        for key in self.values.borrow().iter() {
            let allele = key.as_ref().ok_or_else(|| Failure(3, concat!(
                "java.lang.NullPointerException: Cannot invoke ",
                "\"htsjdk.variant.variantcontext.Allele.isReference()\" because \"a\" is null"
            ).into()))?;
            if allele.isReference() {
                if foundRef {
                    return Err(reference_error(true, false));
                }
                foundRef = true;
            }
        }
        if !foundRef {
            return Err(reference_error(false, false));
        }
        Ok(())
    }
}

pub(crate) fn reference_error(multiple: bool, constructor: bool) -> Failure {
    let class = if constructor {
        "java.lang.IllegalArgumentException"
    } else {
        "org.broadinstitute.hellbender.exceptions.GATKException"
    };
    let count = if multiple { "multiple" } else { "no" };
    Failure(3, format!("{class}: ERROR: {count} reference alleles found in annotation data\n"))
}

pub struct ReducibleAnnotationData<T> {
    rawData: Option<String>,
    attributeMap: Option<AttributeMap<T>>,
}

impl<T> ReducibleAnnotationData<T> {
    pub fn new(inputData: Option<String>) -> Self {
        let mut map = LinkedHashMap::new();
        map.put(Some(Key(Allele::NO_CALL)), None);
        Self::with_map(inputData, AttributeMap::from_storage(Storage::Linked(map)))
    }

    pub(crate) fn with_map(inputData: Option<String>, map: AttributeMap<T>) -> Self {
        Self { rawData: inputData, attributeMap: Some(map) }
    }

    pub fn getRawData(&self) -> Option<&str> {
        self.rawData.as_deref()
    }

    fn map(&self, method: &str) -> HtsResult<&AttributeMap<T>> {
        self.attributeMap.as_ref().ok_or_else(|| Failure(3, format!(
            "java.lang.NullPointerException: Cannot invoke \"java.util.Map.{method}\" because \"this.attributeMap\" is null"
        )))
    }

    pub fn getAlleles(&self) -> HtsResult<AlleleList> {
        Ok(AlleleList::new(self.map("keySet()")?.keys()?))
    }

    pub fn hasAttribute(&self, key: Option<&Allele>) -> HtsResult<bool> {
        self.map("containsKey(Object)")?.containsKey(key)
    }

    pub fn getAttribute(&self, key: Option<&Allele>) -> HtsResult<Option<Rc<T>>> {
        self.map("get(Object)")?.get(key)
    }

    pub fn putAttribute(&self, key: Option<&Allele>, value: Option<Rc<T>>) -> HtsResult<()> {
        let _ = self.map("put(Object, Object)")?.put(key, value)?;
        Ok(())
    }

    pub fn setAttributeMap(&mut self, inputMap: Option<AttributeMap<T>>) {
        self.attributeMap = inputMap;
    }

    pub fn getAttributeMap(&self) -> HtsResult<AttributeMap<T>> {
        self.attributeMap.as_ref().map(AttributeMap::unmodifiable)
            .ok_or_else(|| Failure(3, concat!(
                "java.lang.NullPointerException: Cannot invoke ",
                "\"Object.getClass()\" because \"m\" is null"
            ).into()))
    }

    pub fn validateAllelesList(&self) -> HtsResult<()> {
        self.getAlleles()?.validate()
    }
}
