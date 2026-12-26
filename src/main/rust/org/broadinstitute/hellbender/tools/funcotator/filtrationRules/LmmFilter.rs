use super::{
    filter::{matchOnKeyOrDefault, FuncotationFilter},
    rule::{Context, FuncotationFiltrationRule},
    HtsResult,
};
pub(super) struct LmmFilter;
impl FuncotationFilter for LmmFilter {
    fn getFilterName(&self) -> &'static str {
        "LMM"
    }
}
impl FuncotationFiltrationRule for LmmFilter {
    fn checkRule(&self, c: &Context<'_, '_>) -> HtsResult<bool> {
        Ok(
            matchOnKeyOrDefault(c.entries, "LMMKnown_LMM_FLAGGED", "false")
                .any(|v| v.eq_ignore_ascii_case("true")),
        )
    }
}
