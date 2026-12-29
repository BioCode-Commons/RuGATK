//! Apply the transformation only when the caller requests an element.
#![allow(non_snake_case)]

use crate::{
    close_at_end_iterator::Cursor,
    failure::{Failure, HtsResult},
};

pub struct ReadTransformingIterator<I, F> {
    nestedIterator: I,
    readTransformer: F,
}

impl<I, F> ReadTransformingIterator<I, F>
where
    I: Cursor,
    F: FnMut(I::Item) -> HtsResult<I::Item>,
{
    pub fn new(nestedIterator: I, readTransformer: F) -> Self {
        Self {
            nestedIterator,
            readTransformer,
        }
    }

    pub fn newChecked(nestedIterator: Option<I>, readTransformer: Option<F>) -> HtsResult<Self> {
        let null = || {
            Failure(
                3,
                "java.lang.IllegalArgumentException: Null object is not allowed here.".into(),
            )
        };
        Ok(Self::new(
            nestedIterator.ok_or_else(null)?,
            readTransformer.ok_or_else(null)?,
        ))
    }

    pub fn iterator(&mut self) -> &mut Self {
        self
    }
}

impl<I, F> Cursor for ReadTransformingIterator<I, F>
where
    I: Cursor,
    F: FnMut(I::Item) -> HtsResult<I::Item>,
{
    type Item = I::Item;

    fn hasNext(&mut self) -> HtsResult<bool> {
        self.nestedIterator.hasNext()
    }

    fn next(&mut self) -> HtsResult<Self::Item> {
        if !self.hasNext()? {
            return Err(Failure(
                3,
                "java.util.NoSuchElementException: Iterator exhausted".into(),
            ));
        }
        let read = self.nestedIterator.next()?;
        (self.readTransformer)(read)
    }
}
