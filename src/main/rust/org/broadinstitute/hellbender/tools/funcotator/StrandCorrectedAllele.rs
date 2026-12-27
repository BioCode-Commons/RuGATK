use std::borrow::Cow;
pub(super) fn getBaseString(bases: &str, negative: bool) -> Cow<'_, str> {
    if !negative {
        return Cow::Borrowed(bases);
    }
    Cow::Owned(
        bases
            .bytes()
            .rev()
            .map(|b| match b {
                b'A' => 'T',
                b'C' => 'G',
                b'G' => 'C',
                b'T' => 'A',
                _ => crate::funcotate_segments::shared::MASKED_ANY_BASE,
            })
            .collect(),
    )
}
