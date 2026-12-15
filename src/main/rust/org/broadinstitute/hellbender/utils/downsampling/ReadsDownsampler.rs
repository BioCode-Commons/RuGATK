//! Read-specific extension of the generic sampling interface.
#![allow(non_snake_case)]
use crate::{
    downsampler::Downsampler,
    locus_iterator_by_state::LocusRead,
    reference_types::{Failure, HtsResult},
};
use jni::{objects::GlobalRef, JNIEnv};

pub trait SamplingRead {
    fn nonNull(&self, _message: &str) -> HtsResult<()> {
        Ok(())
    }
    fn nameHash(&self, env: &mut JNIEnv) -> HtsResult<i32>;
}
impl SamplingRead for GlobalRef {
    fn nonNull(&self, message: &str) -> HtsResult<()> {
        if self.as_obj().is_null() {
            return Err(Failure(
                3,
                format!("java.lang.IllegalArgumentException: {message}"),
            ));
        }
        Ok(())
    }
    fn nameHash(&self, env: &mut JNIEnv) -> HtsResult<i32> {
        let name = env
            .call_method(self.as_obj(), "getReadName", "()Ljava/lang/String;", &[])?
            .l()?;
        let name = env.auto_local(name);
        Ok(env.call_method(&name, "hashCode", "()I", &[])?.i()?)
    }
}
impl SamplingRead for LocusRead {
    fn nameHash(&self, _env: &mut JNIEnv) -> HtsResult<i32> {
        Ok(self
            .getName()
            .encode_utf16()
            .fold(0i32, |h, c| h.wrapping_mul(31).wrapping_add(i32::from(c))))
    }
}
pub trait ReadsDownsampler<R: SamplingRead>: Downsampler<R> {
    fn requiresCoordinateSortOrder(&self) -> bool {
        false
    }
    fn signalNoMoreReadsBefore(&mut self, _env: &mut JNIEnv, read: &R) -> HtsResult<()> {
        read.nonNull("Null object is not allowed here.")
    }
}
