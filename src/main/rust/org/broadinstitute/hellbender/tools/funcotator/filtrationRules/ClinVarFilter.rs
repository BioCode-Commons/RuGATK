use super::{
    filter::{containsKey, matchOnKeyOrDefault, FuncotationFilter},
    freq::buildMaxMafRule,
    rule::{Context, FuncotationFiltrationRule},
    HtsResult,
};
pub(super) struct ClinVarFilter;
impl FuncotationFilter for ClinVarFilter {
    fn getFilterName(&self) -> &'static str {
        "CLINVAR"
    }
}
impl FuncotationFiltrationRule for ClinVarFilter {
    fn checkRule(&self, c: &Context<'_, '_>) -> HtsResult<bool> {
        let disease = containsKey(c.entries, "ACMG_recommendation_Disease_Name");
        let significance = matchOnKeyOrDefault(c.entries, "ClinVar_VCF_CLNSIG", "").any(|x| {
            matches!(
                x,
                "Pathogenic" | "Likely_pathogenic" | "Pathogenic/Likely_pathogenic"
            )
        });
        Ok(disease && significance && buildMaxMafRule(0.05)(c.maf))
    }
}
