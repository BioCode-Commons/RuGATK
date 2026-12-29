//! Short-circuit predicates on the native HTSJDK record.
use ruhtsjdk::htsjdk::variant::variantcontext::VariantContext;

pub trait VariantFilter {
    fn test(&self, variant: &VariantContext) -> bool;

    fn and<'a, R: VariantFilter + ?Sized>(&'a self, other: &'a R) -> impl VariantFilter + 'a
    where
        Self: Sized,
    {
        move |vc: &VariantContext| self.test(vc) && other.test(vc)
    }

    fn or<'a, R: VariantFilter + ?Sized>(&'a self, other: &'a R) -> impl VariantFilter + 'a
    where
        Self: Sized,
    {
        move |vc: &VariantContext| self.test(vc) || other.test(vc)
    }

    fn negate(&self) -> impl VariantFilter + '_
    where
        Self: Sized,
    {
        move |vc: &VariantContext| !self.test(vc)
    }
}

impl<F: Fn(&VariantContext) -> bool> VariantFilter for F {
    fn test(&self, vc: &VariantContext) -> bool {
        self(vc)
    }
}
