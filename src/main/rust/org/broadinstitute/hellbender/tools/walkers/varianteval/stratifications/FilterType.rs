use super::*;
pub(super) fn states(readers: &[VCFFileReader]) -> Vec<String> {
    let mut filters = std::collections::BTreeSet::new();
    for reader in readers {
        for filter in reader.getFileHeader().getFilterLines() {
            filters.insert(filter.getID().to_owned());
        }
    }
    filters.insert("PASS".to_owned());
    filters.into_iter().collect()
}
pub(super) fn getRelevantStates(eval: Option<&VC>) -> impl Iterator<Item = &str> {
    let pass = eval.filter(|vc| !vc.isFiltered()).map(|_| "PASS");
    let filters = eval
        .filter(|vc| vc.isFiltered())
        .map(VC::filtersInIterationOrder)
        .unwrap_or_default();
    pass.into_iter().chain(filters.iter().map(String::as_str))
}
