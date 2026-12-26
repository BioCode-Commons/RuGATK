use super::{exac, gnomad, AlleleFrequencyDataSource, HtsResult, Transcript};

// Both ClinVar and LOF evaluate their rules even after a failed predicate.
// Parse the same transcript once while retaining a distinct fully-filtered state.
pub(super) fn frequency(
    entries: &Transcript<'_>,
    source: AlleleFrequencyDataSource,
) -> HtsResult<Option<f64>> {
    match source {
        AlleleFrequencyDataSource::Exac => Ok(Some(exac::getMaxMinorAlleleFreq(entries))),
        AlleleFrequencyDataSource::Gnomad => {
            let present = gnomad::datasetsPresent(entries);
            if gnomad::allFrequenciesFiltered(&present) {
                Ok(None)
            } else {
                Ok(Some(gnomad::getMaxMinorAlleleFreq(entries, &present)?))
            }
        }
    }
}

pub(super) fn buildMaxMafRule(maxMaf: f64) -> impl Fn(Option<f64>) -> bool {
    debug_assert!((0.0..=1.0).contains(&maxMaf));
    move |maf| maf.is_some_and(|minor| minor <= maxMaf)
}
