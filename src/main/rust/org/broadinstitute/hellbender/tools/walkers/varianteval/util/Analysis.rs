//! Metadata carried by @Analysis in the upstream evaluator declaration.
use super::{data_point::DataPoint, molten::Molten};

#[derive(Clone, Copy)]
pub(super) struct Analysis {
    // Optional annotation name, independent of the simple class name.
    pub name: &'static str,
    pub description: &'static str,
    pub fields: Fields,
}

// A single map and scalar fields are mutually exclusive in scanFields.
#[derive(Clone, Copy)]
pub(super) enum Fields {
    DataPoints(&'static [DataPoint]),
    Molten(Molten),
}
