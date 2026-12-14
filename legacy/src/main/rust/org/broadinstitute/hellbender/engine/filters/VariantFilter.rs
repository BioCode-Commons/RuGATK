//! Composable, short-circuit tests on the release HTSJDK VariantContext.
use jni::{errors::Result, objects::JObject, JNIEnv};

pub trait VariantFilter {
    fn test(&self, env: &mut JNIEnv, variant: &JObject) -> Result<bool>;
    fn and<R: VariantFilter>(self, other: R) -> impl VariantFilter
    where
        Self: Sized,
    {
        move |env: &mut JNIEnv, vc: &JObject| Ok(self.test(env, vc)? && other.test(env, vc)?)
    }
    fn or<R: VariantFilter>(self, other: R) -> impl VariantFilter
    where
        Self: Sized,
    {
        move |env: &mut JNIEnv, vc: &JObject| Ok(self.test(env, vc)? || other.test(env, vc)?)
    }
    fn negate(self) -> impl VariantFilter
    where
        Self: Sized,
    {
        move |env: &mut JNIEnv, vc: &JObject| Ok(!self.test(env, vc)?)
    }
}
impl<F> VariantFilter for F
where
    F: Fn(&mut JNIEnv, &JObject) -> Result<bool>,
{
    fn test(&self, env: &mut JNIEnv, vc: &JObject) -> Result<bool> {
        self(env, vc)
    }
}
