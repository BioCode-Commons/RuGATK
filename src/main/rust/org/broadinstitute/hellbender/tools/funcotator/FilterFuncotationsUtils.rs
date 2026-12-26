use super::funcotation_map::{FuncotationMap, Transcript};
/// Decoding already removed empty values and merged duplicate transcript fields.
pub(super) fn getTranscriptFuncotations<'a, 'b>(
    map: &'b FuncotationMap<'a>,
) -> impl Iterator<Item = &'b Transcript<'a>> {
    map.iter().map(|(_, values)| values)
}
