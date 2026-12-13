//! The three standard GATK variant predicates.
use crate::variant_filter::VariantFilter;
use jni::{errors::Result, objects::JObject, JNIEnv};
#[derive(Clone, Copy)]
pub enum VariantFilterLibrary {
    AllowAllVariantsVariantFilter,
    NotSymbolicOrSVVariantFilter,
    PassesFiltersVariantFilter,
}
pub const ALLOW_ALL_VARIANTS: VariantFilterLibrary =
    VariantFilterLibrary::AllowAllVariantsVariantFilter;
pub const NOT_SV_OR_SYMBOLIC: VariantFilterLibrary =
    VariantFilterLibrary::NotSymbolicOrSVVariantFilter;
pub const PASSES_FILTERS: VariantFilterLibrary = VariantFilterLibrary::PassesFiltersVariantFilter;
impl VariantFilterLibrary {
    pub(crate) const fn name(self) -> &'static str {
        match self {
            Self::AllowAllVariantsVariantFilter => "AllowAllVariantsVariantFilter",
            Self::NotSymbolicOrSVVariantFilter => "NotSymbolicOrSVVariantFilter",
            Self::PassesFiltersVariantFilter => "PassesFiltersVariantFilter",
        }
    }
}
impl VariantFilter for VariantFilterLibrary {
    fn test(&self, env: &mut JNIEnv, vc: &JObject) -> Result<bool> {
        let method = match self {
            Self::AllowAllVariantsVariantFilter => return Ok(true),
            Self::NotSymbolicOrSVVariantFilter => "isSymbolicOrSV",
            Self::PassesFiltersVariantFilter => "isFiltered",
        };
        if vc.is_null() {
            let message=format!("Cannot invoke \"htsjdk.variant.variantcontext.VariantContext.{method}()\" because \"variant\" is null");
            env.throw_new("java/lang/NullPointerException", message)?;
            return Err(jni::errors::Error::JavaException);
        }
        Ok(!env.call_method(vc, method, "()Z", &[])?.z()?)
    }
}
