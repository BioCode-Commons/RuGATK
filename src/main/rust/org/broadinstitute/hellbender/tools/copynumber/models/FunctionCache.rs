//! A LinkedHashMap in insertion order for the allele-fraction model.
#![allow(non_snake_case)]
use std::{
    collections::{HashMap, VecDeque},
    hash::Hash,
};

const MAX_SIZE: usize = 100_000;

pub struct FunctionCache<Data, F> {
    mappingFunction: F,
    entries: HashMap<Data, f64>,
    order: VecDeque<Data>,
}

impl<Data: Eq + Hash + Clone, F: Fn(&Data) -> f64> FunctionCache<Data, F> {
    pub fn new(mappingFunction: F) -> Self {
        Self {
            mappingFunction,
            entries: HashMap::new(),
            order: VecDeque::new(),
        }
    }

    pub fn computeIfAbsent(&mut self, key: Data) -> f64 {
        if let Some(value) = self.entries.get(&key) {
            return *value;
        }
        let value = (self.mappingFunction)(&key);
        self.order.push_back(key.clone());
        self.entries.insert(key, value);
        self.removeEldestEntry();
        value
    }

    fn removeEldestEntry(&mut self) {
        // The Java hook tests >= after insertion. At most 99,999 entries survive.
        if self.entries.len() >= MAX_SIZE {
            if let Some(key) = self.order.pop_front() {
                self.entries.remove(&key);
            }
        }
    }

    pub fn size(&self) -> usize {
        self.entries.len()
    }
}
