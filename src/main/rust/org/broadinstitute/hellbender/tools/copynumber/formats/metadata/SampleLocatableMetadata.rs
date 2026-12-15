//! Sample and HTSJDK dictionary used to order and validate copy-number records.
#![allow(non_snake_case)]
use jni::objects::JObject;

pub trait SampleLocatableMetadata {
    fn getSampleName(&self) -> &str;
    fn getSequenceDictionary(&self) -> &JObject<'_>;
}
