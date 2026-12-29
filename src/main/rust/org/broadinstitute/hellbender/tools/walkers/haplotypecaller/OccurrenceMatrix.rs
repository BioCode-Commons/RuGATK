//! Presence matrix for a map of rows to collections of column names.
#![allow(non_snake_case)]

use crate::failure::{Failure, HtsResult};
use rupicard_jdk::java::{
    lang::{object::{JavaEq, JavaHash}, throwable::JdkUnsupported},
    util::{hash_map::ComparableHashMap, hash_set::HashSet},
};
use std::{
    collections::HashMap,
    fmt::{Display, Write},
};

pub struct OccurrenceMatrix<'a, R, C> {
    rowNames: Vec<&'a R>,
    colNames: Vec<&'a C>,
    // A hash is only a lookup hint. Resolve collisions with Object.equals.
    col2idx: HashMap<i32, Vec<usize>>,
    // Each column stores 64 rows per word, low bit first.
    occurrenceMatrix: Vec<Vec<u64>>,
    debug: Option<Box<dyn Fn(&str) + Send + Sync>>,
}

fn unsupported(error: JdkUnsupported) -> Failure {
    Failure(69, error.to_string())
}

impl<'a, R, C: JavaEq + JavaHash> OccurrenceMatrix<'a, R, C> {
    /// Supply one entry per row, in the encounter order of the input map.
    /// Repeated columns within a row set the same bit.
    pub fn new<L: AsRef<[C]>>(input_map: &'a [(R, L)]) -> Self {
        let mut result = Self {
            rowNames: Vec::with_capacity(input_map.len()),
            colNames: Vec::new(),
            col2idx: HashMap::new(),
            occurrenceMatrix: Vec::new(),
            debug: None,
        };
        let words = input_map.len().div_ceil(64);
        for (row, columns) in input_map {
            let r = result.rowNames.len();
            result.rowNames.push(row);
            for col in columns.as_ref() {
                let candidates = result.col2idx.entry(col.java_hash()).or_default();
                let index = candidates.iter().copied().find(|&i| col.java_equals(result.colNames[i]));
                let c = match index {
                    Some(i) => i,
                    None => {
                        let i = result.colNames.len();
                        result.colNames.push(col);
                        result.occurrenceMatrix.push(vec![0; words]);
                        candidates.push(i);
                        i
                    }
                };
                result.occurrenceMatrix[c][r / 64] |= 1_u64 << (r % 64);
            }
        }
        result
    }

    pub fn setDebugLogger(&mut self, logger: impl Fn(&str) + Send + Sync + 'static) {
        self.debug = Some(Box::new(logger));
    }

    /// Preserve the upstream spelling and nested-loop pair order.
    pub fn nonCoOcurringColumns(&self) -> Vec<(&'a C, &'a C)> {
        let mut result = Vec::new();
        for (i, first) in self.occurrenceMatrix.iter().enumerate() {
            for j in i + 1..self.colNames.len() {
                let second = &self.occurrenceMatrix[j];
                if !first.iter().zip(second).any(|(&a, &b)| a & b != 0) {
                    result.push((self.colNames[i], self.colNames[j]));
                }
            }
        }
        result
    }
}

impl<'a, R, C: JavaEq + JavaHash + Display> OccurrenceMatrix<'a, R, C> {
    fn vertex(&self, col: &C) -> HtsResult<usize> {
        self.col2idx.get(&col.java_hash())
            .and_then(|indices| indices.iter().copied().find(|&i| col.java_equals(self.colNames[i])))
            .ok_or_else(|| Failure(3, format!(
                "java.lang.IllegalArgumentException: no such vertex in graph: {col}"
            )))
    }

    fn orderedComponent(&self, order: &[usize]) -> HtsResult<Vec<&'a C>> {
        if let &[only] = order {
            return Ok(vec![self.colNames[only]]);
        }
        // A HashSet may request a tree bin on the ninth insertion into a
        // bucket. When the original hash codes are distinct, Integer keys
        // preserve the same spread hashes, tree comparisons and root moves.
        // The JDK's spread function is bijective on 32-bit values.
        if order.len() >= 9 {
            let mut byHash = ComparableHashMap::<i32, _>::new();
            let unique = order.iter().all(|&i| {
                let col = self.colNames[i];
                byHash.put(col.java_hash(), col).is_none()
            });
            if unique {
                return Ok(byHash.values().copied().collect());
            }
        }
        // Equal hashes do not imply equal columns. Replay the original keys
        // in BFS order and keep the strict guard for unknown tree tie-breaks.
        let mut component = HashSet::new();
        for &i in order {
            component.add(self.colNames[i]).map_err(unsupported)?;
        }
        let members = component.iter().map_err(unsupported)?.copied().collect();
        Ok(members)
    }

    /// JGraphT 1.1.0 visits components breadth first in vertex insertion order.
    /// Its listener exposes the members of each component in Java HashSet order.
    pub fn getIndependentSets(&self, pairs: &[(&C, &C)]) -> HtsResult<Vec<Vec<&'a C>>> {
        let mut neighbors = vec![Vec::new(); self.colNames.len()];
        for &(left, right) in pairs {
            let i = self.vertex(left)?;
            let j = self.vertex(right)?;
            if i == j {
                return Err(Failure(3, "java.lang.IllegalArgumentException: loops not allowed".into()));
            }
            neighbors[i].push(j);
            neighbors[j].push(i);
        }

        let mut result = Vec::new();
        let mut seen = vec![false; self.colNames.len()];
        let mut queue = Vec::new();
        for root in 0..self.colNames.len() {
            if seen[root] {
                continue;
            }
            queue.clear();
            seen[root] = true;
            queue.push(root);
            let mut head = 0;
            while let Some(&i) = queue.get(head) {
                head += 1;
                for &j in &neighbors[i] {
                    // Repeated or reversed edges cannot enqueue a vertex twice.
                    if !seen[j] {
                        seen[j] = true;
                        queue.push(j);
                    }
                }
            }
            result.push(self.orderedComponent(&queue)?);
        }
        if let Some(debug) = &self.debug {
            debug(&format!(
                "GIS: Received {} alleles that generate {} connected components",
                self.colNames.len(), result.len()
            ));
            debug("GIS: Here are the components:");
            for (i, component) in result.iter().enumerate() {
                let mut message = format!("---- GIS: ({i}) ");
                for col in component {
                    write!(message, " {col}").expect("writing to a String");
                }
                debug(&message);
            }
        }
        Ok(result)
    }
}
