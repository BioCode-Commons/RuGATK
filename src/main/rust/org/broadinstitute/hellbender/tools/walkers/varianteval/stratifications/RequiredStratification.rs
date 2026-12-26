//! Fixed class set selected by RequiredStratification.class.isAssignableFrom.
use super::strat::Stratifier;

pub(super) const MEMBERS: [Stratifier; 2] = [
    Stratifier::CompFeatureInput,
    Stratifier::EvalFeatureInput,
];
