use super::{filter::FuncotationFilter, HtsResult, VC};
pub(super) trait TwoPassFuncotationFilter: FuncotationFilter {
    fn firstPassApply(&mut self, variant: &VC) -> HtsResult<()>;
    fn afterFirstPass(&mut self) -> HtsResult<()>;
}
