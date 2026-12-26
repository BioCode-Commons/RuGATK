#![allow(non_snake_case)]
use crate::copy_number_metadata::Metadata;

pub trait SampleMetadata: Metadata {
    fn getSampleName(&self) -> &str;
}
