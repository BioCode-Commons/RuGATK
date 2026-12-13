//! Ordered GATK transformations over the original HTSJDK VariantContext objects.
#![allow(non_snake_case)]
use jni::{
    errors::Result,
    objects::{GlobalRef, JObject},
    JNIEnv,
};
use std::rc::Rc;
#[derive(Clone)]
pub enum VariantTransformer {
    Identity,
    Function(GlobalRef),
    Sequence(Rc<(Self, Self)>),
}
impl VariantTransformer {
    pub fn identity() -> Self {
        Self::Identity
    }
    pub fn andThen(&self, after: &Self) -> Self {
        Self::Sequence(Rc::new((self.clone(), after.clone())))
    }
    pub fn compose(&self, before: &Self) -> Self {
        before.andThen(self)
    }
    pub fn apply<'j>(&self, env: &mut JNIEnv<'j>, vc: JObject<'j>) -> Result<JObject<'j>> {
        match self {
            Self::Identity => Ok(vc),
            Self::Function(f) => env
                .call_method(
                    f,
                    "apply",
                    "(Ljava/lang/Object;)Ljava/lang/Object;",
                    &[(&vc).into()],
                )?
                .l(),
            Self::Sequence(pair) => {
                let first = pair.0.apply(env, vc)?;
                pair.1.apply(env, first)
            }
        }
    }
}
