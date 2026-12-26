//! NestedIntegerArray.java, three- and four-key storage for the recalibration
//! tables. Read group and quality are preallocated. The quality-score table
//! and the additional tables are accessed together on every base, so store
//! the leaves sharing (read group, quality, event) in one contiguous row.
#![allow(non_snake_case)]
use std::collections::BTreeMap;

pub(crate) struct NestedIntegerArray<T, const Q: usize, const E: usize, const C: usize> {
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

impl<T, const Q: usize, const E: usize, const C: usize> NestedIntegerArray<T, Q, E, C> {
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
