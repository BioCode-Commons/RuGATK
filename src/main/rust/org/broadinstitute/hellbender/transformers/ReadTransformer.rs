//! In-place operation on an owned SAM record. Composition preserves Java evaluation order.
#![allow(non_snake_case)]
use crate::failure::HtsResult;
use ruhtsjdk::htsjdk::samtools::SAMRecord;

pub trait ReadTransformer: Sized {
    fn apply(&self, read: &mut SAMRecord) -> HtsResult<()>;

    fn andThen<T: ReadTransformer>(self, after: T) -> Chain<Self, T> {
        Chain(self, after)
    }
    fn compose<T: ReadTransformer>(self, before: T) -> Chain<T, Self> {
        Chain(before, self)
    }
}

pub struct Chain<A, B>(A, B);
impl<A: ReadTransformer, B: ReadTransformer> ReadTransformer for Chain<A, B> {
    fn apply(&self, read: &mut SAMRecord) -> HtsResult<()> {
        self.0.apply(read)?;
        self.1.apply(read)
    }
}

pub struct Identity;
pub fn identity() -> Identity {
    Identity
}
impl ReadTransformer for Identity {
    fn apply(&self, _: &mut SAMRecord) -> HtsResult<()> {
        Ok(())
    }
}
