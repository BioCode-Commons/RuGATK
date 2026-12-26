//! Complete state domains are needed even when a state has no observations.
use super::VariantEvalArgumentCollection;
use crate::simple_interval::SimpleInterval;

pub(super) trait Stratifier<T> {
    fn getAllStates(
        self,
        options: &VariantEvalArgumentCollection,
        ranges: &[SimpleInterval],
    ) -> Vec<T>;
}
