#![allow(non_snake_case)]
use super::reader_splitter::ReaderSplitter;
use crate::{
    reference_types::{Failure, HtsResult},
    sam_record_read::ReadData,
};
use jni::{
    objects::{JObject, JString},
    JNIEnv,
};
pub(super) trait ReadGroupSplitter {
    fn getSplitByFunction(&self) -> jni::objects::JMethodID;
}
fn value(
    env: &mut JNIEnv,
    group: &JObject,
    method: jni::objects::JMethodID,
) -> HtsResult<Option<String>> {
    if group.is_null() {
        let exception = env.new_object("java/lang/NullPointerException", "()V", &[])?;
        env.throw(jni::objects::JThrowable::from(exception))?;
        return Err(crate::java_stack_trace::Site::new(
            "org.broadinstitute.hellbender.tools.readersplitters.ReadGroupSplitter",
            "getSplitBy",
            "ReadGroupSplitter.java",
            19,
        )
        .propagates(env, Failure(3, "java.lang.NullPointerException".into())));
    }
    // SAFETY: each splitter resolves this ()String method on
    // SAMReadGroupRecord when it is created. The release header owns group.
    let raw = unsafe {
        env.call_method_unchecked(group, method, jni::signature::ReturnType::Object, &[])
    }?
    .l()?;
    if raw.is_null() {
        return Ok(None);
    }
    let value: String = env.get_string(&JString::from(raw))?.into();
    Ok(Some(value))
}
impl<T: ReadGroupSplitter> ReaderSplitter for T {
    fn getSplitBy(&self, read: &mut ReadData, header: &JObject) -> HtsResult<Option<String>> {
        let group = crate::read_utils::getSAMReadGroupRecord(read, header)?;
        value(read.env, &group, self.getSplitByFunction())
    }
    fn getSplitsBy(&self, env: &mut JNIEnv, header: &JObject) -> HtsResult<Vec<Option<String>>> {
        let groups = env
            .call_method(header, "getReadGroups", "()Ljava/util/List;", &[])?
            .l()?;
        let size = env.call_method(&groups, "size", "()I", &[])?.i()?;
        (0..size)
            .map(|i| {
                env.with_local_frame(8, |env| {
                    let group = env
                        .call_method(&groups, "get", "(I)Ljava/lang/Object;", &[i.into()])?
                        .l()?;
                    value(env, &group, self.getSplitByFunction())
                })
            })
            .collect()
    }
}
