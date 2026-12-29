//! The three standard GATK variant predicates.
use crate::variant_filter::VariantFilter;
use ruhtsjdk::htsjdk::variant::variantcontext::VariantContext;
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
    #[inline]
    fn test(&self, vc: &VariantContext) -> bool {
        match self {
            Self::AllowAllVariantsVariantFilter => true,
            Self::NotSymbolicOrSVVariantFilter => !vc.isSymbolicOrSV(),
            Self::PassesFiltersVariantFilter => !vc.isFiltered(),
        }
    }
}
