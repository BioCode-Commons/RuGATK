//! Flatten per-input results and give the mapping function one final sentinel.
#![allow(non_snake_case)]
pub(crate) fn applyMapFunc<I, O, E, F>(
    mut flatMapFunc: F,
    inputIterator: impl IntoIterator<Item = I>,
    sentinel: Option<I>,
) -> impl Iterator<Item = Result<O, E>>
where
    F: FnMut(I) -> Result<Vec<O>, E>,
{
    inputIterator
        .into_iter()
        .chain(sentinel)
        .flat_map(move |input| {
            let (outputs, error) = match flatMapFunc(input) {
                Ok(outputs) => (outputs, None),
                Err(e) => (Vec::new(), Some(e)),
            };
            outputs.into_iter().map(Ok).chain(error.map(Err))
        })
}
