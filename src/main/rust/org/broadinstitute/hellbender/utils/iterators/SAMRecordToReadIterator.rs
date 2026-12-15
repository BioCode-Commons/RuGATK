//! Adapt an HTSJDK SAMRecord iterator to reads in the caller's JNI frames.
#![allow(non_snake_case)]

use crate::{
    reference_types::{Failure, HtsResult},
    sam_record_read::{callBoolean, callObject, Methods, ReadData},
};
use jni::{objects::{JMethodID, JObject}, JNIEnv};

/// The data source owns and closes the iterator. The method bindings live
/// for the traversal, while each SAMRecord belongs to its own local frame.
pub(crate) struct SAMRecordToReadIterator<'a, 'j> {
    samIterator: &'a JObject<'j>,
    methods: &'a Methods,
    hasNext: JMethodID,
    next: JMethodID,
}

impl<'a, 'j> SAMRecordToReadIterator<'a, 'j> {
    pub(crate) fn new(
        env: &mut JNIEnv,
        samIterator: &'a JObject<'j>,
        methods: &'a Methods,
    ) -> HtsResult<Self> {
        let hasNext = env.get_method_id("java/util/Iterator", "hasNext", "()Z")?;
        let next = env.get_method_id("java/util/Iterator", "next", "()Ljava/lang/Object;")?;
        Ok(Self { samIterator, methods, hasNext, next })
    }

    #[inline]
    pub(crate) fn hasNext(&self, env: &mut JNIEnv) -> HtsResult<bool> {
        // SAFETY: both single-reader and merging iterators implement
        // java.util.Iterator. The cached zero-argument method returns boolean.
        Ok(unsafe { callBoolean(env, self.samIterator, self.hasNext, &[]) }?)
    }

    #[inline]
    pub(crate) fn next<'read, 'frame>(
        &'read self,
        env: &'read mut JNIEnv<'frame>,
        onNextError: impl FnOnce(&mut JNIEnv<'frame>, Failure) -> Failure,
    ) -> HtsResult<ReadData<'read, 'frame>> {
        // SAFETY: the Iterator.next() method returns the SAMRecord as Object.
        // The data source decorates only failures of next, before adaptation.
        let record = unsafe { callObject(env, self.samIterator, self.next, &[]) }
            .map_err(|error| onNextError(env, error.into()))?;
        ReadData::new(env, self.methods, record)
    }

    pub(crate) fn iterator(&self) -> &Self {
        self
    }
}
