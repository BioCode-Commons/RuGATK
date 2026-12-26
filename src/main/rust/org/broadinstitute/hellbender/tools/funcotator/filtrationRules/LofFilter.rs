use super::{
    filter::{matchOnKeyOrDefault, FuncotationFilter},
    freq::buildMaxMafRule,
    rule::{Context, FuncotationFiltrationRule},
    HtsResult,
};
pub(super) struct LofFilter;
impl FuncotationFilter for LofFilter {
    fn getFilterName(&self) -> &'static str {
        "LOF"
    }
}
impl FuncotationFiltrationRule for LofFilter {
    fn checkRule(&self, c: &Context<'_, '_>) -> HtsResult<bool> {
        let class = matchOnKeyOrDefault(c.entries, c.classification, "").any(|v| {
            matches!(
                v,
                "FRAME_SHIFT_DEL"
                    | "FRAME_SHIFT_INS"
                    | "NONSENSE"
                    | "START_CODON_DEL"
                    | "SPLICE_SITE"
            )
        });
        let mechanism =
            matchOnKeyOrDefault(c.entries, "ACMGLMMLof_LOF_Mechanism", "").any(|v| v == "YES");
        Ok(class && mechanism && buildMaxMafRule(0.01)(c.maf))
    }
}
