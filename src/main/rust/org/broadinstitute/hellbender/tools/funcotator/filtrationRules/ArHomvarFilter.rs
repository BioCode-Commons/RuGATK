use super::{
    ar::{AR_INFO_VALUE, AUTOSOMAL_RECESSIVE_GENES},
    filter::FuncotationFilter,
    internal,
    rule::{Context, FuncotationFiltrationRule},
    HtsResult,
};
pub(super) struct ArHomvarFilter;
impl FuncotationFilter for ArHomvarFilter {
    fn getFilterName(&self) -> &'static str {
        AR_INFO_VALUE
    }
}
impl FuncotationFiltrationRule for ArHomvarFilter {
    fn checkRule(&self, c: &Context<'_, '_>) -> HtsResult<bool> {
        let interesting = c
            .entries
            .iter()
            .any(|(k, v)| *k == c.gene && AUTOSOMAL_RECESSIVE_GENES.contains(&v.as_ref()));
        Ok(interesting && c.variant.getHomVarCount().map_err(internal)? > 0)
    }
}
