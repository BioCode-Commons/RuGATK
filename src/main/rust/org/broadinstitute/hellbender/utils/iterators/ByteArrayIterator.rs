//! Iterator over the original Java byte array with an exclusive stop index.
#![allow(non_snake_case)]
use crate::reference_types::{Failure, HtsResult};
use jni::{objects::JByteArray, JNIEnv};

pub struct ByteArrayIterator<'j> {
    byteArray: JByteArray<'j>,
    currentPosition: i32,
    stopIndex: i32,
}
pub(crate) fn validIndex(index: i32, len: i32) -> HtsResult<()> {
    use crate::sample_list::SampleListError;
    crate::utils::validIndex(index, len)
        .map(|_| ())
        .map_err(|e| match e {
            SampleListError::IllegalArgumentException(m) => {
                Failure(3, format!("java.lang.IllegalArgumentException: {m}"))
            }
            _ => unreachable!("validIndex can only reject an invalid index"),
        })
}
impl<'j> ByteArrayIterator<'j> {
    pub fn new(env: &JNIEnv, byteArray: JByteArray<'j>) -> HtsResult<Self> {
        let stopIndex = env.get_array_length(&byteArray)?;
        Ok(Self {
            byteArray,
            currentPosition: 0,
            stopIndex,
        })
    }
    pub fn range(
        env: &JNIEnv,
        byteArray: JByteArray<'j>,
        firstIndex: i32,
        stopIndex: i32,
    ) -> HtsResult<Self> {
        let length = env.get_array_length(&byteArray)?;
        if length != 0 || firstIndex != 0 {
            validIndex(firstIndex, length)?;
        }
        if stopIndex > length {
            return Err(Failure(3,format!("java.lang.IllegalArgumentException: stopIndex is {stopIndex} yet we only have {length} bytes.")));
        }
        if stopIndex < firstIndex {
            return Err(Failure(3,format!("java.lang.IllegalArgumentException: stopIndex<firstIndex ({stopIndex}<{firstIndex})")));
        }
        Ok(Self {
            byteArray,
            currentPosition: firstIndex,
            stopIndex,
        })
    }
    pub fn hasNext(&self) -> bool {
        self.currentPosition < self.stopIndex
    }
    pub fn next(&mut self, env: &JNIEnv) -> HtsResult<i8> {
        if !self.hasNext() {
            return Err(Failure(
                3,
                "java.util.NoSuchElementException: No more elements in byte array".into(),
            ));
        }
        let mut byte = [0];
        env.get_byte_array_region(&self.byteArray, self.currentPosition, &mut byte)?;
        self.currentPosition += 1;
        Ok(byte[0])
    }
}
