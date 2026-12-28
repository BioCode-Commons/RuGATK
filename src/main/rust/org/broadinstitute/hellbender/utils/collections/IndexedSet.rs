//! The insertion-order indexed set underpinning IndexedSampleList in GATK.
#![allow(non_snake_case)]
use crate::sample_list::{illegal, SampleResult};
use crate::utils::validIndex;
use std::{collections::HashMap, hash::Hash, sync::Arc};

pub struct IndexedSet<E: Eq + Hash + ?Sized> {
    elements: Vec<Arc<E>>,
    indexByElement: HashMap<Arc<E>, i32>,
}
impl<E: Eq + Hash + ?Sized> IndexedSet<E> {
    pub fn new(initialCapacity: i32) -> SampleResult<Self> {
        if initialCapacity < 0 {
            return Err(illegal(format!("Illegal Capacity: {initialCapacity}")));
        }
        Ok(Self {
            elements: Vec::with_capacity(initialCapacity as usize),
            indexByElement: HashMap::with_capacity(initialCapacity as usize),
        })
    }

    /// IndexedSet(Collection). Java validates the entire collection before insertion.
    pub fn fromCollection(values: Option<&[Option<Arc<E>>]>) -> SampleResult<Self> {
        let values = values.ok_or_else(|| illegal("input values cannot be null"))?;
        if values.iter().any(Option::is_none) {
            return Err(illegal("values can't contain nulls"));
        }
        let mut set = Self::new(values.len() as i32)?;
        for value in values.iter().flatten() {
            set.add(Some(value.clone()))?;
        }
        Ok(set)
    }

    /// IndexedSet(E...). The null error reports the next unique index.
    pub fn fromArray(values: Option<&[Option<Arc<E>>]>) -> SampleResult<Self> {
        let values = values.ok_or_else(|| illegal("input values cannot be null"))?;
        let mut set = Self::new(values.len() as i32)?;
        for value in values {
            let value = value.as_ref().ok_or_else(|| {
                illegal(format!("null element not allowed: index == {}", set.size()))
            })?;
            set.add(Some(value.clone()))?;
        }
        Ok(set)
    }
    pub fn asList(&self) -> &[Arc<E>] {
        &self.elements
    }
    pub fn iterator(&self) -> std::slice::Iter<'_, Arc<E>> {
        self.asList().iter()
    }
    pub fn size(&self) -> i32 {
        self.elements.len() as i32
    }
    pub fn contains(&self, value: Option<&E>) -> bool {
        value.is_some_and(|value| self.indexByElement.contains_key(value))
    }
    pub fn add(&mut self, value: Option<Arc<E>>) -> SampleResult<bool> {
        let value = value.ok_or_else(|| illegal("the input argument cannot be null"))?;
        if self.contains(Some(&value)) {
            return Ok(false);
        }
        let index = self.size();
        self.elements.push(value.clone());
        self.indexByElement.insert(value, index);
        Ok(true)
    }
    pub fn remove(&mut self, value: Option<&E>) -> SampleResult<bool> {
        let index = self.indexOf(value)?;
        if index == -1 {
            return Ok(false);
        }
        let previous = self.elements.remove(index as usize);
        self.indexByElement.remove(previous.as_ref());
        for (offset, element) in self.elements[index as usize..].iter().enumerate() {
            self.indexByElement
                .insert(element.clone(), index + offset as i32);
        }
        Ok(true)
    }
    pub fn clear(&mut self) {
        self.elements.clear();
        self.indexByElement.clear();
    }
    /// equals(Object) accepts null and unrelated objects. The overload
    /// taking an IndexedSet rejects null before comparing insertion order.
    pub fn equalsObject(&self, other: Option<&dyn std::any::Any>) -> bool
    where
        E: 'static,
    {
        other.and_then(|value| value.downcast_ref::<Self>())
            .is_some_and(|set| std::ptr::eq(self, set) || self.elements == set.elements)
    }

    pub fn equals(&self, other: Option<&Self>) -> SampleResult<bool> {
        let other = other.ok_or_else(|| illegal("other cannot be null"))?;
        Ok(self.elements == other.elements)
    }
    pub fn hashCode(&self, elementHashCode: impl Fn(&E) -> i32) -> i32 {
        self.elements.iter().fold(1i32, |result, e| {
            result.wrapping_mul(31).wrapping_add(elementHashCode(e))
        })
    }
    pub fn get(&self, index: i32) -> SampleResult<&E> {
        let index = validIndex(index, self.size())?;
        Ok(&self.elements[index as usize])
    }
    pub fn indexOf(&self, value: Option<&E>) -> SampleResult<i32> {
        let value = value.ok_or_else(|| illegal("the query object cannot be null"))?;
        Ok(self.indexByElement.get(value).copied().unwrap_or(-1))
    }
}
