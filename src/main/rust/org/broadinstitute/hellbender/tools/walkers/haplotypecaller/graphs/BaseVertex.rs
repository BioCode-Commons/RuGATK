//! Sequence data shared by the assembly graph vertex types.
#![allow(non_snake_case)]
#[cfg(feature = "htsjdk-jni")]
use crate::failure::HtsResult;
use crate::kmer::byteHash;
#[cfg(feature = "htsjdk-jni")]
use jni::{
    objects::{GlobalRef, JClass, JMethodID, JObject},
    JNIEnv,
};
use std::{fmt, rc::Rc};
#[derive(Clone)]
pub struct BaseVertex {
    sequence: Rc<[u8]>,
    additionalInfo: String,
    cachedHashCode: i32,
}
impl BaseVertex {
    pub fn new(sequence: Rc<[u8]>) -> Self {
        let cachedHashCode = byteHash(&sequence, 1);
        Self {
            sequence,
            additionalInfo: String::new(),
            cachedHashCode,
        }
    }
    pub fn length(&self) -> i32 {
        self.sequence.len() as i32
    }
    pub fn isEmpty(&self) -> bool {
        self.sequence.is_empty()
    }
    pub fn seqEquals(&self, b: &Self) -> bool {
        self.sequence == b.sequence
    }
    pub fn hashCode(&self) -> i32 {
        self.cachedHashCode
    }
    pub fn getSequence(&self) -> &[u8] {
        &self.sequence
    }
    pub fn getSequenceString(&self) -> String {
        String::from_utf8_lossy(&self.sequence).into_owned()
    }
    pub fn getAdditionalSequence(&self, _source: bool) -> &[u8] {
        self.getSequence()
    }
    pub fn setAdditionalInfo(&mut self, info: String) {
        self.additionalInfo = info
    }
    pub fn getAdditionalInfo(&self) -> &str {
        &self.additionalInfo
    }
    pub fn hasAmbiguousSequence(&self) -> bool {
        self.sequence
            .iter()
            .any(|b| !matches!(b.to_ascii_uppercase(), b'A' | b'T' | b'G' | b'C'))
    }
}
impl PartialEq for BaseVertex {
    fn eq(&self, b: &Self) -> bool {
        self.cachedHashCode == b.cachedHashCode && self.seqEquals(b)
    }
}
impl Eq for BaseVertex {}
impl fmt::Display for BaseVertex {
    fn fmt(&self, f: &mut fmt::Formatter) -> fmt::Result {
        f.write_str(&self.getSequenceString())
    }
}
#[cfg(feature = "htsjdk-jni")]
pub use jni::JNIEnv as GraphContext;
/// Local bindings for the identity objects used as JGraphT keys. The strong
/// class reference keeps both method IDs valid throughout graph construction.
#[cfg(feature = "htsjdk-jni")]
pub(crate) struct GraphObjects {
    class: GlobalRef,
    constructor: JMethodID,
    hashCode: JMethodID,
}
#[cfg(feature = "htsjdk-jni")]
impl GraphObjects {
    pub fn new(env: &mut JNIEnv) -> HtsResult<Self> {
        let class = env.find_class("java/lang/Object")?;
        let class = env.auto_local(class);
        Ok(Self {
            constructor: env.get_method_id(&*class, "<init>", "()V")?,
            hashCode: env.get_method_id(&*class, "hashCode", "()I")?,
            class: env.new_global_ref(&*class)?,
        })
    }
    pub fn token<'j>(&self, env: &mut JNIEnv<'j>) -> HtsResult<JObject<'j>> {
        let class: &JClass = self.class.as_obj().into();
        // SAFETY: constructor is Object.<init>()V from this live class.
        Ok(unsafe { env.new_object_unchecked(class, self.constructor, &[])? })
    }
    pub fn identity(&self, env: &mut JNIEnv) -> HtsResult<Identity> {
        use jni::signature::{Primitive, ReturnType};
        let o = self.token(env)?;
        let o = env.auto_local(o);
        // SAFETY: the receiver is the non-null Object just created above. The
        // cached hashCode()I takes no arguments and returns a Java int.
        let hash = unsafe {
            env.call_method_unchecked(
                &*o,
                self.hashCode,
                ReturnType::Primitive(Primitive::Int),
                &[],
            )?
        }
        .i()?;
        Ok(Identity {
            object: env.new_global_ref(&*o)?,
            hash,
        })
    }
}
#[cfg(feature = "htsjdk-jni")]
#[derive(Clone)]
pub(crate) struct Identity {
    object: GlobalRef,
    pub hash: i32,
}
#[cfg(feature = "htsjdk-jni")]
impl Identity {
    pub fn object(&self) -> &JObject<'static> {
        self.object.as_obj()
    }
}

#[cfg(not(feature = "htsjdk-jni"))]
#[path = "BaseVertex/identity.rs"]
mod identity;
#[cfg(not(feature = "htsjdk-jni"))]
pub use identity::GraphContext;
#[cfg(not(feature = "htsjdk-jni"))]
pub(crate) use identity::{GraphObjects, Identity};
