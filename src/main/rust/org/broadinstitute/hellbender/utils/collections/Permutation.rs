//! Index mapping between two ordered collections.
#![allow(non_snake_case)]
use crate::failure::HtsResult;
#[cfg(feature = "htsjdk-jni")]
use jni::JNIEnv;

pub trait Permutation<E> {
    fn isPartial(&self) -> bool;
    fn isNonPermuted(&self) -> bool;
    fn toIndex(
        &self,
        #[cfg(feature = "htsjdk-jni")] env: &mut JNIEnv,
        fromIndex: i32,
    ) -> HtsResult<i32>;
    fn fromIndex(&self, toIndex: i32) -> HtsResult<i32>;
    fn isKept(&self, fromIndex: i32) -> HtsResult<bool>;
    fn fromSize(&self) -> i32 {
        self.fromList().len() as i32
    }
    fn toSize(&self) -> i32 {
        self.toList().len() as i32
    }
    fn fromList(&self) -> &[E];
    fn toList(&self) -> &[E];
}
