//! A mapped end with a mapped mate suppresses unpaired candidates at
//! the same fragment key even when its mate falls outside the traversal.
use crate::reads_key::{KeyForFragment, ReadEnd};
pub(crate) struct EmptyFragment {
    pub(crate) key: KeyForFragment,
}
impl EmptyFragment {
    pub(crate) fn new(end: ReadEnd) -> Self {
        Self { key: end.key() }
    }
}
