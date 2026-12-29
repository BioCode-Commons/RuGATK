//! Preserve the look-ahead of PushToPullIterator at construction and at
//! each next() call. Borrow the caller's context only while pulling inputs.
#![allow(non_snake_case)]
use crate::{
    failure::{Failure, HtsResult},
    push_pull_transformer_native::PushPullTransformer,
};
use rupicard_jdk::java::util::random::Random;
use std::{iter::Peekable, marker::PhantomData};
pub struct PushToPullIterator<T, I: Iterator, Transform, Context = Random> {
    inputElements: Peekable<I>,
    transformer: Transform,
    cachedElements: std::vec::IntoIter<T>,
    nextElement: Option<T>,
    context: PhantomData<fn(&mut Context)>,
}
impl<T, Input, I, Transform, Context> PushToPullIterator<T, I, Transform, Context>
where
    I: Iterator<Item = HtsResult<Input>>,
    Transform: PushPullTransformer<T, Context, Input>,
{
    pub fn new(inputElements: I, transformer: Transform, context: &mut Context) -> HtsResult<Self> {
        let mut iter = Self {
            inputElements: inputElements.peekable(),
            transformer,
            cachedElements: Vec::new().into_iter(),
            nextElement: None,
            context: PhantomData,
        };
        iter.advanceToNextElement(context)?;
        Ok(iter)
    }
    /// Check both arguments before the constructor performs any lookahead.
    pub fn newChecked(
        inputElements: Option<I>,
        transformer: Option<Transform>,
        context: &mut Context,
    ) -> HtsResult<Self> {
        let inputElements = inputElements.ok_or_else(|| {
            Failure(3, "java.lang.IllegalArgumentException: iterator must not be null".into())
        })?;
        let transformer = transformer.ok_or_else(|| {
            Failure(3, "java.lang.IllegalArgumentException: transformer must not be null".into())
        })?;
        Self::new(inputElements, transformer, context)
    }
    pub fn iterator(&mut self) -> &mut Self {
        self
    }
    pub fn hasNext(&self) -> bool {
        self.nextElement.is_some()
    }
    pub fn next(&mut self, context: &mut Context) -> HtsResult<T> {
        if self.nextElement.is_none() {
            return Err(Failure(
                3,
                "java.util.NoSuchElementException: next() called when there are no more items".into(),
            ));
        }
        Ok(self
            .advanceToNextElement(context)?
            .expect("checked existing value"))
    }
    pub fn transformer(&self) -> &Transform {
        &self.transformer
    }
    fn advanceToNextElement(&mut self, context: &mut Context) -> HtsResult<Option<T>> {
        let next = if self.readyToReleaseItems() || self.fillCache(context)? {
            self.cachedElements.next()
        } else {
            None
        };
        Ok(std::mem::replace(&mut self.nextElement, next))
    }
    fn readyToReleaseItems(&self) -> bool {
        self.cachedElements.len() != 0
    }
    fn fillCache(&mut self, context: &mut Context) -> HtsResult<bool> {
        // The upstream iterator checks input availability first, including
        // the case where a coordinate change just produced a full batch.
        loop {
            match self.inputElements.peek() {
                None => {
                    self.transformer.signalEndOfInput()?;
                    break;
                }
                Some(Ok(_)) if self.transformer.hasFinalizedItems() => break,
                Some(_) => {
                    self.transformer
                        .submit(self.inputElements.next().expect("peeked item")?, context)?;
                }
            }
        }
        self.cachedElements = self.transformer.consumeFinalizedItems().into_iter();
        Ok(self.readyToReleaseItems())
    }
    pub fn remove(&mut self) -> HtsResult<()> {
        Err(Failure(
            3,
            "java.lang.UnsupportedOperationException: Cannot remove records via a Push".into(),
        ))
    }
}
