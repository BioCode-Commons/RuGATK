#![allow(non_snake_case)]
use crate::{reference_types::HtsResult, sam_record_read::ReadData};
use jni::{objects::JObject, JNIEnv};
pub(super) trait ReaderSplitter {
    fn getSplitsBy(&self, env: &mut JNIEnv, header: &JObject) -> HtsResult<Vec<Option<String>>>;
    fn getSplitBy(&self, read: &mut ReadData, header: &JObject) -> HtsResult<Option<String>>;
}
