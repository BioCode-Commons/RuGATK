//! The insertion-order indexed set shared by the sample and allele lists.
#![allow(non_snake_case)]
use crate::sample_list::{illegal, SampleResult};
use crate::utils::validIndex;
use std::{borrow::Borrow, collections::{hash_map::Entry, HashMap}, hash::Hash, marker::PhantomData, sync::Arc};

/// Sample names share their UTF-16 storage through Arc. The allele type
/// already shares its bytes and needs contiguous values for AlleleList.
pub type IndexedSet<E> = OrderedValues<E, Arc<E>>;
pub(crate) type InlineIndexedSet<E> = OrderedValues<E, E>;

pub struct OrderedValues<E: ?Sized, V> {
    elements: Vec<V>,
    indexByElement: HashMap<V, i32>,
    key: PhantomData<fn(&E)>,
}
impl<E: Eq + Hash + ?Sized, V: Eq + Hash + Clone + Borrow<E>> OrderedValues<E, V> {
    pub fn new(initialCapacity: i32) -> SampleResult<Self> {
        if initialCapacity < 0 {
            return Err(illegal(format!("Illegal Capacity: {initialCapacity}")));
        }
        Ok(Self {
            elements: Vec::with_capacity(initialCapacity as usize),
            indexByElement: HashMap::with_capacity(initialCapacity as usize),
            key: PhantomData,
        })
    }

    /// IndexedSet(Collection). Java validates the entire collection before insertion.
    pub fn fromCollection(values: Option<&[Option<V>]>) -> SampleResult<Self> {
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
    pub fn fromArray(values: Option<&[Option<V>]>) -> SampleResult<Self> {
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
    pub fn asList(&self) -> &[V] {
        &self.elements
    }
    pub fn iterator(&self) -> std::slice::Iter<'_, V> {
        self.asList().iter()
    }
    pub fn size(&self) -> i32 {
        self.elements.len() as i32
    }
    pub fn contains(&self, value: Option<&E>) -> bool {
        value.is_some_and(|value| self.indexByElement.contains_key(value))
    }
    pub fn add(&mut self, value: Option<V>) -> SampleResult<bool> {
        let value = value.ok_or_else(|| illegal("the input argument cannot be null"))?;
        match self.indexByElement.entry(value) {
            Entry::Occupied(_) => Ok(false),
            Entry::Vacant(slot) => {
                let index = self.elements.len() as i32;
                self.elements.push(slot.key().clone());
                slot.insert(index);
                Ok(true)
            }
        }
    }
    pub fn remove(&mut self, value: Option<&E>) -> SampleResult<bool> {
        let index = self.indexOf(value)?;
        if index == -1 {
            return Ok(false);
        }
        let previous = self.elements.remove(index as usize);
        self.indexByElement.remove::<E>(previous.borrow());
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
        V: 'static,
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
            result.wrapping_mul(31).wrapping_add(elementHashCode(e.borrow()))
        })
    }
    pub fn get(&self, index: i32) -> SampleResult<&E> {
        let index = validIndex(index, self.size())?;
        Ok(self.elements[index as usize].borrow())
    }
    pub fn indexOf(&self, value: Option<&E>) -> SampleResult<i32> {
        let value = value.ok_or_else(|| illegal("the query object cannot be null"))?;
        Ok(self.indexByElement.get(value).copied().unwrap_or(-1))
    }
}
