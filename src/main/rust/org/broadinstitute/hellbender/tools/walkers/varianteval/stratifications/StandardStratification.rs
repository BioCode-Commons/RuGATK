//! Fixed class set selected by StandardStratification.class.isAssignableFrom.
use super::strat::Stratifier;

pub(super) const MEMBERS: [Stratifier; 2] = [Stratifier::JexlExpression, Stratifier::Novelty];
