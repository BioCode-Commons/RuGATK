//! Close the resource only when hasNext observes exhaustion.
#![allow(non_snake_case)]
use crate::failure::{Failure, HtsResult};

/// Keep hasNext separate from next so probing cannot advance the source.
/// Some Java iterators support removal after returning an element.
pub trait Cursor {
    type Item;
    fn hasNext(&mut self) -> HtsResult<bool>;
    fn next(&mut self) -> HtsResult<Self::Item>;
    fn remove(&mut self) -> HtsResult<()> {
        Err(Failure(
            3,
            "java.lang.UnsupportedOperationException: remove".into(),
        ))
    }
    fn forEachRemaining(
        &mut self,
        mut action: impl FnMut(Self::Item) -> HtsResult<()>,
    ) -> HtsResult<()> {
        while self.hasNext()? {
            action(self.next()?)?;
        }
        Ok(())
    }
}

/// Adapt a collection iterator without pulling an element during hasNext.
/// In particular, a map closure must not run merely to probe availability.
pub struct CollectionCursor<I>(pub I);

impl<I: ExactSizeIterator> Cursor for CollectionCursor<I> {
    type Item = I::Item;

    fn hasNext(&mut self) -> HtsResult<bool> {
        Ok(self.0.len() != 0)
    }

    fn next(&mut self) -> HtsResult<Self::Item> {
        self.0
            .next()
            .ok_or_else(|| Failure(3, "java.util.NoSuchElementException".into()))
    }
}

pub struct CloseAtEndIterator<I, C> {
    iterator: I,
    closeable: C,
}

impl<I: Cursor, C: FnMut() -> HtsResult<()>> CloseAtEndIterator<I, C> {
    pub fn new(iterator: I, closeable: C) -> Self {
        Self {
            iterator,
            closeable,
        }
    }
}

impl<I: Cursor, C: FnMut() -> HtsResult<()>> Cursor for CloseAtEndIterator<I, C> {
    type Item = I::Item;
    fn hasNext(&mut self) -> HtsResult<bool> {
        let hasNext = self.iterator.hasNext()?;
        // The upstream iterator retries close on each false return.
        if !hasNext {
            (self.closeable)()
                .map_err(|e| Failure(3, format!("java.lang.RuntimeException: {}", e.1)))?;
        }
        Ok(hasNext)
    }
    fn next(&mut self) -> HtsResult<Self::Item> {
        self.iterator.next()
    }
    fn remove(&mut self) -> HtsResult<()> {
        self.iterator.remove()
    }
    fn forEachRemaining(
        &mut self,
        action: impl FnMut(Self::Item) -> HtsResult<()>,
    ) -> HtsResult<()> {
        self.iterator.forEachRemaining(action)
    }
}
