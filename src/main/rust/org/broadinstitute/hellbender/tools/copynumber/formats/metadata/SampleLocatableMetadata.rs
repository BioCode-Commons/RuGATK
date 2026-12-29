//! A table with one named sample and a sequence dictionary. Inherit both
//! accessors so callers borrow the original metadata without an adapter.
use crate::{
    copy_number_sample_metadata::SampleMetadata,
    locatable_metadata::LocatableMetadata,
};

pub trait SampleLocatableMetadata: LocatableMetadata + SampleMetadata {}
