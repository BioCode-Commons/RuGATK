use super::{HtsResult, Transcript, VC};
pub(super) struct Context<'a, 'b> {
    pub entries: &'b Transcript<'a>,
    pub variant: &'b VC,
    pub maf: Option<f64>,
    pub classification: &'b str,
    pub gene: &'b str,
}
pub(super) trait FuncotationFiltrationRule {
    fn checkRule(&self, context: &Context<'_, '_>) -> HtsResult<bool>;
}
