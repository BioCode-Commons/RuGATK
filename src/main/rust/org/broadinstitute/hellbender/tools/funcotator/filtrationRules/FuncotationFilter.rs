use super::{
    rule::{Context, FuncotationFiltrationRule},
    HtsResult, Transcript,
};

pub(super) trait FuncotationFilter: FuncotationFiltrationRule {
    fn getFilterName(&self) -> &'static str;
    fn checkFilter(&self, context: &Context<'_, '_>) -> HtsResult<bool> {
        self.checkRule(context)
    }
}

pub(super) fn containsKey(entries: &Transcript<'_>, key: &str) -> bool {
    entries.iter().any(|(name, _)| *name == key)
}

pub(super) fn matchOnKeyOrDefault<'a, 'b: 'a>(
    entries: &'a Transcript<'b>,
    key: &'a str,
    default: &'a str,
) -> impl Iterator<Item = &'a str> {
    let mut matched = entries
        .iter()
        .filter(move |(k, _)| *k == key)
        .map(|(_, v)| v.as_ref());
    std::iter::once(matched.next().unwrap_or(default)).chain(matched)
}
