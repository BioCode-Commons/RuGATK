//! Kmer window and cached Java hash.
#![allow(non_snake_case)]
use crate::failure::{Failure, HtsResult};
use std::{
    fmt,
    hash::{Hash, Hasher},
    rc::Rc,
};
pub(crate) fn invalid(msg: impl fmt::Display) -> Failure {
    Failure(3, format!("java.lang.IllegalArgumentException: {msg}"))
}
pub(crate) fn bounds(i: i32, n: usize) -> Failure {
    Failure(
        3,
        format!("java.lang.ArrayIndexOutOfBoundsException: Index {i} out of bounds for length {n}"),
    )
}
pub(crate) fn byteHash(b: &[u8], seed: i32) -> i32 {
    b.iter().fold(seed, |h, &x| {
        h.wrapping_mul(31).wrapping_add(x as i8 as i32)
    })
}
#[derive(Clone, Debug)]
pub struct Kmer {
    bases: Rc<[u8]>,
    start: usize,
    length: usize,
    hash: i32,
}
impl Kmer {
    pub fn new(bases: Rc<[u8]>, start: i32, length: i32) -> HtsResult<Self> {
        if start < 0 {
            return Err(invalid(format!("start must be >= 0 but got {start}")));
        }
        if length < 0 {
            return Err(invalid(format!("length must be >= 0 but got {length}")));
        }
        let stop = start as usize + length as usize;
        if stop > bases.len() {
            return Err(invalid(format!("start + length {stop} must be <= bases.length {} but got {start} with length {length}",bases.len())));
        }
        let hash = byteHash(&bases[start as usize..stop], 0);
        Ok(Self {
            bases,
            start: start as usize,
            length: length as usize,
            hash,
        })
    }
    pub fn fromBases(bases: Rc<[u8]>) -> Self {
        let length = bases.len();
        let hash = byteHash(&bases, 0);
        Self {
            bases,
            start: 0,
            length,
            hash,
        }
    }
    pub fn length(&self) -> i32 {
        self.length as i32
    }
    pub fn subKmer(&self, newStart: i32, newLength: i32) -> HtsResult<Self> {
        Self::new(
            self.bases.clone(),
            (self.start as i32).wrapping_add(newStart),
            newLength,
        )
    }
    pub fn window(&self) -> &[u8] {
        &self.bases[self.start..self.start + self.length]
    }
    pub fn bases(&mut self) -> Rc<[u8]> {
        if self.start != 0 || self.length != self.bases.len() {
            self.bases = Rc::from(self.window());
            self.start = 0
        }
        self.bases.clone()
    }
    pub fn getDifferingPositions(
        &self,
        other: &Self,
        maxDistance: i32,
        differingIndeces: &mut [i32],
        differingBases: &mut [u8],
    ) -> HtsResult<i32> {
        if maxDistance <= 0 {
            return Err(invalid(format!(
                "maxDistance must be positive but was {maxDistance}"
            )));
        }
        if self.length != other.length {
            return Ok(0);
        }
        let mut dist = 0;
        // GATK indexes other.bases from zero even for a nonzero offset.
        // The first excess difference is stored before the distance check.
        for (i, &base) in self.window().iter().enumerate() {
            let b = other.bases[i];
            if base != b {
                if dist >= differingIndeces.len() {
                    return Err(bounds(dist as i32, differingIndeces.len()));
                }
                differingIndeces[dist] = i as i32;
                if dist >= differingBases.len() {
                    return Err(bounds(dist as i32, differingBases.len()));
                }
                differingBases[dist] = b;
                dist += 1;
                if dist > maxDistance as usize {
                    return Ok(-1);
                }
            }
        }
        Ok(dist as i32)
    }
    pub fn hashCode(&self) -> i32 {
        self.hash
    }
}
impl PartialEq for Kmer {
    fn eq(&self, b: &Self) -> bool {
        self.hash == b.hash && self.length == b.length && self.window() == b.window()
    }
}
impl Eq for Kmer {}
impl Hash for Kmer {
    fn hash<H: Hasher>(&self, state: &mut H) {
        state.write_i32(self.hash)
    }
}
impl fmt::Display for Kmer {
    fn fmt(&self, f: &mut fmt::Formatter) -> fmt::Result {
        write!(f, "Kmer{{{}}}", String::from_utf8_lossy(self.window()))
    }
}

impl Kmer {
    #[cfg(feature = "htsjdk-jni")]
    pub fn fromString(env: &mut jni::JNIEnv, value: &jni::objects::JObject) -> HtsResult<Self> {
        crate::utils::nonNull(value)?;
        let bytes = env.call_method(value, "getBytes", "()[B", &[])?.l()?;
        let bytes = env.auto_local(jni::objects::JByteArray::from(bytes));
        Ok(Self::fromBases(env.convert_byte_array(&*bytes)?.into()))
    }

    pub fn start(&self) -> i32 {
        self.start as i32
    }

    // Keep the JVM default charset and avoid materializing bases() in-place:
    // the backing array and start offset are observable in getDifferingPositions.
    #[cfg(feature = "htsjdk-jni")]
    pub fn toString<'j>(&self, env: &mut jni::JNIEnv<'j>) -> HtsResult<jni::objects::JString<'j>> {
        env.with_local_frame_returning_local(12, |env| {
            let bytes = env.byte_array_from_slice(self.window())?;
            let text = env.new_object("java/lang/String", "([BII)V", &[
                (&bytes).into(), 0i32.into(), self.length().into(),
            ])?;
            Ok(crate::logging_utils::formatJava(env, "Kmer{%s}", &[&text])?.into())
        }).map(Into::into)
    }
}
