//! Ordered operations on an owned record. A transformer can replace the
//! record in its slot, and identity never clones its fields.
#![allow(non_snake_case)]
use crate::failure::HtsResult;
use ruhtsjdk::htsjdk::variant::variantcontext::VariantContext;

pub trait VariantTransformer: Sized {
    fn apply(&mut self, record: &mut VariantContext) -> HtsResult<()>;

    fn andThen<T: VariantTransformer>(self, after: T) -> Chain<Self, T> {
        Chain(self, after)
    }

    fn compose<T: VariantTransformer>(self, before: T) -> Chain<T, Self> {
        Chain(before, self)
    }
}

impl<F: FnMut(&mut VariantContext) -> HtsResult<()>> VariantTransformer for F {
    #[inline]
    fn apply(&mut self, record: &mut VariantContext) -> HtsResult<()> {
        self(record)
    }
}

pub struct Chain<A, B>(A, B);

impl<A: VariantTransformer, B: VariantTransformer> VariantTransformer for Chain<A, B> {
    #[inline]
    fn apply(&mut self, record: &mut VariantContext) -> HtsResult<()> {
        self.0.apply(record)?;
        self.1.apply(record)
    }
}

pub struct Identity;

pub fn identity() -> Identity {
    Identity
}

impl VariantTransformer for Identity {
    #[inline]
    fn apply(&mut self, _: &mut VariantContext) -> HtsResult<()> {
        Ok(())
    }
}
