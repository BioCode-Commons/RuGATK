//! A query is independent of the bounds used for a full traversal.
#![allow(non_snake_case)]

use crate::{failure::HtsResult, simple_interval::SimpleInterval};
use std::ops::ControlFlow;

pub trait GATKDataSource<T> {
    type Query<'r>: Iterator<Item = HtsResult<T>>
    where
        Self: 'r;

    fn query(&mut self, interval: &SimpleInterval) -> HtsResult<Self::Query<'_>>;

    /// Drive the source's Iterable traversal with one live stream at a time.
    /// Break stops before any later query (e.g. the unplaced reads) is opened.
    fn iterator<B>(
        &mut self,
        visit: impl FnMut(T) -> HtsResult<ControlFlow<B>>,
    ) -> HtsResult<ControlFlow<B>>;
}
