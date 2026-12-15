//! File and memory-backed sources for reference windows.
#![allow(non_snake_case)]
use crate::{
    byte_array_iterator::ByteArrayIterator,
    reference_file_source::ReferenceFileSource,
    reference_memory_source::ReferenceMemorySource,
    reference_types::{Failure, HtsResult},
    simple_interval::SimpleInterval,
    utils_reference_bases::ReferenceBases,
};
use jni::{
    objects::{JByteArray, JObject},
    JNIEnv,
};

pub fn of(
    env: &mut JNIEnv,
    path: &JObject,
    preserveAmbiguityCodesAndCapitalization: bool,
) -> HtsResult<ReferenceFileSource> {
    ReferenceFileSource::new(env, path, preserveAmbiguityCodesAndCapitalization)
}
pub fn ofBases(
    env: &JNIEnv,
    bases: ReferenceBases,
    dict: &JObject,
) -> HtsResult<ReferenceMemorySource> {
    ReferenceMemorySource::new(env, bases, dict)
}

pub trait ReferenceDataSource {
    fn queryAndPrefetch<'j>(
        &mut self,
        env: &mut JNIEnv<'j>,
        contig: &str,
        start: i64,
        stop: i64,
    ) -> HtsResult<JObject<'j>>;
    fn queryAndPrefetchInterval<'j>(
        &mut self,
        env: &mut JNIEnv<'j>,
        interval: &SimpleInterval,
    ) -> HtsResult<JObject<'j>> {
        self.queryAndPrefetch(
            env,
            interval.getContig(),
            i64::from(interval.getStart()),
            i64::from(interval.getEnd()),
        )
    }
    fn query<'j>(
        &mut self,
        env: &mut JNIEnv<'j>,
        interval: &SimpleInterval,
    ) -> HtsResult<ByteArrayIterator<'j>> {
        let bases = prefetchBases(env, self, interval)?;
        ByteArrayIterator::new(env, bases)
    }
    fn getSequenceDictionary<'j>(&self, env: &mut JNIEnv<'j>) -> HtsResult<JObject<'j>>;
    fn close(&self, _env: &mut JNIEnv) -> HtsResult<()> {
        Ok(())
    }
    fn iterator(&self) -> HtsResult<ByteArrayIterator<'_>> {
        Err(Failure(3,"java.lang.UnsupportedOperationException: Iteration over entire reference not yet implemented".into()))
    }
}
pub(crate) fn prefetchBases<'j>(
    env: &mut JNIEnv<'j>,
    src: &mut (impl ReferenceDataSource + ?Sized),
    interval: &SimpleInterval,
) -> HtsResult<JByteArray<'j>> {
    let bases = env.with_local_frame_returning_local(24, |env| -> HtsResult<_> {
        let seq = src.queryAndPrefetchInterval(env, interval)?;
        Ok(env.call_method(seq, "getBases", "()[B", &[])?.l()?)
    })?;
    Ok(bases.into())
}
