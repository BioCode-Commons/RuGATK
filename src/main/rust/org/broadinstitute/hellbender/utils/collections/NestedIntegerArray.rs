//! NestedIntegerArray.java, including specialized storage for the recalibration
//! tables. Read group and quality are preallocated. The quality-score table
//! and the additional tables are accessed together on every base, so store
//! the leaves sharing (read group, quality, event) in one contiguous row.
#![allow(non_snake_case)]
use std::collections::BTreeMap;

pub(crate) struct PackedRecalibrationArray<T, const Q: usize, const E: usize, const C: usize> {
    rows: Vec<Row<T, C>>,
}

pub(crate) struct Row<T, const C: usize> {
    pub(crate) score: Option<T>,
    pub(crate) optional: [Column<T>; C],
}

pub(crate) struct Column<T> {
    small: Vec<Option<T>>,
    large: BTreeMap<i32, Option<T>>,
}

impl<T, const Q: usize, const E: usize, const C: usize> PackedRecalibrationArray<T, Q, E, C> {
    pub(crate) fn new(groups: usize) -> Self {
        const { assert!(Q > 0 && E > 0) };
        let rows = (0..groups * Q * E)
            .map(|_| Row {
                score: None,
                optional: std::array::from_fn(|_| Column {
                    small: Vec::new(),
                    large: BTreeMap::new(),
                }),
            })
            .collect();
        Self { rows }
    }

    pub(crate) fn getDimensions(&self) -> [usize; 3] {
        [self.rows.len() / (Q * E), Q, E]
    }

    /// Tables::update validates quality at the read boundary. Event indices
    /// come from the cached EventType enum and groups from the same header
    /// used to size this array. Keep the slice bounds check on the row.
    #[inline]
    fn row(&mut self, group: usize, quality: usize, event: usize) -> &mut Row<T, C> {
        debug_assert!(quality < Q && event < E);
        &mut self.rows[(group * Q + quality) * E + event]
    }

    /// A valid leaf is a writable Option so increment-or-create needs no
    /// second traversal when an observation first populates the slot.
    #[inline]
    pub(crate) fn get3Keys(&mut self, g: usize, q: usize, e: usize) -> &mut Option<T> {
        &mut self.row(g, q, e).score
    }

    #[inline]
    pub(crate) fn get4Keys(
        &mut self,
        table: usize,
        g: usize,
        q: usize,
        key: i32,
        e: usize,
    ) -> &mut Option<T> {
        // BaseRecalibrationEngine skips negative covariate keys before
        // incrementDatum4keys, so a negative sentinel cannot reach storage.
        debug_assert!(key >= 0);
        self.row(g, q, e).optional[table].slot(key)
    }

    pub(crate) fn rows(self) -> impl Iterator<Item = Row<T, C>> {
        self.rows.into_iter()
    }

    pub(crate) fn rowsMut(&mut self) -> impl Iterator<Item = &mut Row<T, C>> {
        self.rows.iter_mut()
    }
}

impl<T> Column<T> {
    /// A dense prefix covers short contexts and common read cycles. The
    /// cutoff only affects allocation. Both regions have ascending keys.
    #[inline]
    pub(crate) fn slot(&mut self, key: i32) -> &mut Option<T> {
        if key < 4096 {
            let i = key as usize;
            if i >= self.small.len() {
                self.small.resize_with(i + 1, || None);
            }
            &mut self.small[i]
        } else {
            self.large.entry(key).or_default()
        }
    }

    /// Non-null leaves of a single (group, quality, event) column.
    pub(crate) fn getAllLeaves(self) -> impl Iterator<Item = (i32, T)> {
        self.small
            .into_iter()
            .enumerate()
            .map(|(i, v)| (i as i32, v))
            .chain(self.large)
            .filter_map(|(key, value)| value.map(|datum| (key, datum)))
    }
}

use crate::failure::{Failure, HtsResult};

/// General-purpose counterpart of NestedIntegerArray.java. A branch exists
/// independently of the leaf values, so storing null still creates a path.
pub struct NestedIntegerArray<T> {
    dimensions: Vec<i32>,
    data: Level<T>,
}

enum Level<T> {
    Branch(Vec<Option<Box<Level<T>>>>),
    Values(Vec<Option<T>>),
}

pub struct Leaf<'a, T> {
    pub keys: Vec<i32>,
    pub value: &'a T,
}

impl<'a, T> Leaf<'a, T> {
    pub fn new(keys: Vec<i32>, value: &'a T) -> Self {
        Self { keys, value }
    }
}

fn bounds(index: i32, length: usize) -> Failure {
    Failure(3,format!("java.lang.ArrayIndexOutOfBoundsException: Index {index} out of bounds for length {length}"))
}

fn slots<V>(size: i32) -> HtsResult<Vec<Option<V>>> {
    let len = usize::try_from(size)
        .map_err(|_| Failure(3, format!("java.lang.NegativeArraySizeException: {size}")))?;
    let mut result = Vec::new();
    result
        .try_reserve_exact(len)
        .map_err(|_| Failure(3, "java.lang.OutOfMemoryError: Java heap space".into()))?;
    result.resize_with(len, || None);
    Ok(result)
}

impl<T> NestedIntegerArray<T> {
    const NUM_DIMENSIONS_TO_PREALLOCATE: usize = 2;

    pub fn new(dimensions: &[i32]) -> HtsResult<Self> {
        if dimensions.is_empty() {
            return Err(Failure(3,"java.lang.IllegalArgumentException: There must be at least one dimension to an NestedIntegerArray".into()));
        }
        let mut data = Self::allocate(dimensions)?;
        Self::preallocateArray(
            &mut data,
            dimensions,
            dimensions.len().min(Self::NUM_DIMENSIONS_TO_PREALLOCATE),
        )?;
        Ok(Self {
            dimensions: dimensions.to_vec(),
            data,
        })
    }

    pub fn getDimensions(&self) -> &[i32] {
        &self.dimensions
    }

    /// The Java accessor returns the underlying int[], not a defensive copy.
    /// Existing arrays keep their original capacities after a bound changes.
    pub fn getDimensionsMut(&mut self) -> &mut [i32] {
        &mut self.dimensions
    }

    fn allocate(dims: &[i32]) -> HtsResult<Level<T>> {
        if dims.len() == 1 {
            Ok(Level::Values(slots(dims[0])?))
        } else {
            Ok(Level::Branch(slots(dims[0])?))
        }
    }

    fn preallocateArray(data: &mut Level<T>, dims: &[i32], remaining: usize) -> HtsResult<()> {
        if remaining <= 1 {
            return Ok(());
        }
        if let Level::Branch(branches) = data {
            for slot in branches {
                let mut sub = Self::allocate(&dims[1..])?;
                Self::preallocateArray(&mut sub, &dims[1..], remaining - 1)?;
                *slot = Some(Box::new(sub));
            }
        }
        Ok(())
    }

    fn leaf(key: i32, array: Option<&Level<T>>) -> HtsResult<Option<&T>> {
        match array {
            None => Ok(None),
            Some(Level::Values(values)) => values
                .get(key as usize)
                .map(Option::as_ref)
                .ok_or_else(|| bounds(key, values.len())),
            Some(Level::Branch(nodes)) => match nodes
                .get(key as usize)
                .ok_or_else(|| bounds(key, nodes.len()))?
            {
                None => Ok(None),
                Some(_) => Err(Failure(
                    3,
                    "java.lang.ClassCastException: expected a leaf value, found a nested array"
                        .into(),
                )),
            },
        }
    }

    fn nextDimension(key: i32, array: Option<&Level<T>>) -> HtsResult<Option<&Level<T>>> {
        match array {
            None => Ok(None),
            Some(Level::Branch(nodes)) => nodes
                .get(key as usize)
                .map(Option::as_deref)
                .ok_or_else(|| bounds(key, nodes.len())),
            Some(Level::Values(_)) => Err(Failure(
                3,
                "java.lang.ClassCastException: expected a nested array".into(),
            )),
        }
    }

    pub fn get(&self, keys: &[i32]) -> HtsResult<Option<&T>> {
        let mut level = &self.data;
        let last = self.dimensions.len() - 1;
        for (i, &limit) in self.dimensions[..last].iter().enumerate() {
            let k = *keys.get(i).ok_or_else(|| bounds(i as i32, keys.len()))?;
            if k >= limit {
                return Ok(None);
            }
            let Some(next) = Self::nextDimension(k, Some(level))? else {
                return Ok(None);
            };
            level = next;
        }
        // Unlike the fixed-arity getters the last subscript is unchecked
        // until the actual array access. Surplus keys are ignored.
        let key = *keys
            .get(last)
            .ok_or_else(|| bounds(last as i32, keys.len()))?;
        Self::leaf(key, Some(level))
    }

    pub fn get1Key(&self, key0: i32) -> HtsResult<Option<&T>> {
        Self::leaf(key0, Some(&self.data))
    }

    #[inline]
    fn fixed<const N: usize>(&self, keys: [i32; N]) -> HtsResult<Option<&T>> {
        // Java checks all upper bounds before the first dereference.
        for (i, &k) in keys.iter().enumerate() {
            let limit = *self
                .dimensions
                .get(i)
                .ok_or_else(|| bounds(i as i32, self.dimensions.len()))?;
            if k >= limit {
                return Ok(None);
            }
        }
        let mut level = Some(&self.data);
        for &k in &keys[..N - 1] {
            level = Self::nextDimension(k, level)?;
        }
        Self::leaf(keys[N - 1], level)
    }

    pub fn get2Keys(&self, key0: i32, key1: i32) -> HtsResult<Option<&T>> {
        self.fixed([key0, key1])
    }
    pub fn get3Keys(&self, key0: i32, key1: i32, key2: i32) -> HtsResult<Option<&T>> {
        self.fixed([key0, key1, key2])
    }
    pub fn get4Keys(&self, key0: i32, key1: i32, key2: i32, key3: i32) -> HtsResult<Option<&T>> {
        self.fixed([key0, key1, key2, key3])
    }

    pub fn put(&mut self, value: Option<T>, keys: &[i32]) -> HtsResult<()> {
        let n = self.dimensions.len();
        if keys.len() != n {
            return Err(Failure(3,format!("java.lang.IllegalArgumentException: Exactly {n} keys should be passed to this NestedIntegerArray but {} were provided",keys.len())));
        }
        let mut level = &mut self.data;
        for (i, &k) in keys[..n - 1].iter().enumerate() {
            let limit = self.dimensions[i];
            if k >= limit {
                return Err(Failure(3,format!("java.lang.IllegalArgumentException: Key {k} is too large for dimension {i} (max is {})",limit.wrapping_sub(1))));
            }
            let Level::Branch(branches) = level else {
                unreachable!("fixed rank")
            };
            let len = branches.len();
            let node = branches.get_mut(k as usize).ok_or_else(|| bounds(k, len))?;
            level = match node {
                Some(next) => next.as_mut(),
                None => node
                    .insert(Box::new(Self::allocate(&self.dimensions[i + 1..])?))
                    .as_mut(),
            };
        }
        let Level::Values(values) = level else {
            unreachable!("fixed rank")
        };
        let len = values.len();
        let k = keys[n - 1];
        *values.get_mut(k as usize).ok_or_else(|| bounds(k, len))? = value;
        Ok(())
    }

    pub fn getAllValues(&self) -> Vec<&T> {
        let mut result = Vec::new();
        Self::fillAllValues(&self.data, &mut result);
        result
    }

    fn fillAllValues<'a>(array: &'a Level<T>, result: &mut Vec<&'a T>) {
        match array {
            Level::Values(values) => result.extend(values.iter().flatten()),
            Level::Branch(nodes) => {
                for child in nodes.iter().flatten() {
                    Self::fillAllValues(child, result);
                }
            }
        }
    }

    pub fn getAllLeaves(&self) -> Vec<Leaf<'_, T>> {
        let mut result = Vec::new();
        let mut path = Vec::with_capacity(self.dimensions.len());
        Self::fillAllLeaves(&self.data, &mut path, &mut result);
        result
    }

    fn fillAllLeaves<'a>(array: &'a Level<T>, path: &mut Vec<i32>, result: &mut Vec<Leaf<'a, T>>) {
        match array {
            Level::Branch(nodes) => {
                for (k, child) in nodes.iter().enumerate() {
                    if let Some(child) = child {
                        path.push(k as i32);
                        Self::fillAllLeaves(child, path, result);
                        path.pop();
                    }
                }
            }
            Level::Values(values) => {
                for (k, slot) in values.iter().enumerate() {
                    if let Some(value) = slot {
                        result.push(Leaf::new(Self::appendToPath(path, k as i32), value));
                    }
                }
            }
        }
    }

    fn appendToPath(path: &[i32], newKey: i32) -> Vec<i32> {
        let mut keys = Vec::with_capacity(path.len() + 1);
        keys.extend_from_slice(path);
        keys.push(newKey);
        keys
    }
}
