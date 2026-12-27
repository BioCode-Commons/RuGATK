//! Preserve the look-ahead of PushToPullIterator at construction and at
//! each next() call. The RNG is borrowed only while pulling new inputs.
#![allow(non_snake_case)]
use crate::{
    failure::HtsResult, push_pull_transformer_native::PushPullTransformer, queryname_sam::exception,
};
use rupicard_jdk::java::util::random::Random;
use std::iter::Peekable;
pub struct PushToPullIterator<T, I: Iterator, Transform> {
    inputElements: Peekable<I>,
    transformer: Transform,
    cachedElements: std::vec::IntoIter<T>,
    nextElement: Option<T>,
}
impl<T, I: Iterator<Item = HtsResult<T>>, Transform: PushPullTransformer<T>>
    PushToPullIterator<T, I, Transform>
{
    pub fn new(inputElements: I, transformer: Transform, random: &mut Random) -> HtsResult<Self> {
        let mut iter = Self {
            inputElements: inputElements.peekable(),
            transformer,
            cachedElements: Vec::new().into_iter(),
            nextElement: None,
        };
        iter.advanceToNextElement(random)?;
        Ok(iter)
    }
    pub fn hasNext(&self) -> bool {
        self.nextElement.is_some()
    }
    pub fn next(&mut self, random: &mut Random) -> HtsResult<T> {
        if self.nextElement.is_none() {
            return Err(exception(
                "java.util.NoSuchElementException",
                "next() called when there are no more items",
            ));
        }
        Ok(self
            .advanceToNextElement(random)?
            .expect("checked existing value"))
    }
    pub fn transformer(&self) -> &Transform {
        &self.transformer
    }
    fn advanceToNextElement(&mut self, random: &mut Random) -> HtsResult<Option<T>> {
        let next = if self.readyToReleaseItems() || self.fillCache(random)? {
            self.cachedElements.next()
        } else {
            None
        };
        Ok(std::mem::replace(&mut self.nextElement, next))
    }
    fn readyToReleaseItems(&self) -> bool {
        self.cachedElements.len() != 0
    }
    fn fillCache(&mut self, random: &mut Random) -> HtsResult<bool> {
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
                        .submit(self.inputElements.next().expect("peeked item")?, random)?;
                }
            }
        }
        self.cachedElements = self.transformer.consumeFinalizedItems().into_iter();
        Ok(self.readyToReleaseItems())
    }
    pub fn remove(&mut self) -> HtsResult<()> {
        Err(exception(
            "java.lang.UnsupportedOperationException",
            "Cannot remove records via a Push",
        ))
    }
}
