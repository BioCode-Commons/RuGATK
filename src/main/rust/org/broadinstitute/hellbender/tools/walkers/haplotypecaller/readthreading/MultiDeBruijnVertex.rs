//! A kmer vertex exposes the full sequence at a source and the suffix elsewhere.
#![allow(non_snake_case)]
use crate::base_vertex::GraphContext;
use crate::{
    base_vertex::{BaseVertex, GraphObjects, Identity},
    failure::HtsResult,
    kmer::bounds,
};
#[cfg(feature = "htsjdk-jni")]
use jni::objects::JObject;
use std::{
    fmt,
    ops::{Deref, DerefMut},
    rc::Rc,
};
pub struct MultiDeBruijnVertex {
    base: BaseVertex,
    identity: Identity,
    mergeIdenticalNodes: bool,
}
impl MultiDeBruijnVertex {
    pub fn new(
        env: &mut GraphContext,
        sequence: Rc<[u8]>,
        mergeIdenticalNodes: bool,
    ) -> HtsResult<Self> {
        let objects = GraphObjects::new(env)?;
        Self::newIn(env, &objects, sequence, mergeIdenticalNodes)
    }
    pub(crate) fn newIn(
        env: &mut GraphContext,
        objects: &GraphObjects,
        sequence: Rc<[u8]>,
        mergeIdenticalNodes: bool,
    ) -> HtsResult<Self> {
        Ok(Self {
            base: BaseVertex::new(sequence),
            identity: objects.identity(env)?,
            mergeIdenticalNodes,
        })
    }
    pub fn hashCode(&self) -> i32 {
        if self.mergeIdenticalNodes {
            self.base.hashCode()
        } else {
            self.identity.hash
        }
    }
    #[cfg(not(feature = "htsjdk-jni"))]
    pub(crate) fn key(&self) -> u64 {
        self.identity.key
    }
    #[cfg(feature = "htsjdk-jni")]
    pub(crate) fn key(&self) -> &JObject<'static> {
        self.identity.object()
    }
    pub fn addRead(&self, _name: &str) {} // KEEP_TRACK_OF_READS is false in 4.7.0.0.
    pub fn getKmerSize(&self) -> i32 {
        self.length()
    }
    pub fn getSuffix(&self) -> HtsResult<u8> {
        self.getSequence()
            .last()
            .copied()
            .ok_or_else(|| bounds(-1, 0))
    }
    fn getSuffixAsArray(&self) -> HtsResult<&[u8]> {
        let ix = self.getSuffix()? as i8;
        if ix < 0 {
            return Err(bounds(ix as i32, 256));
        }
        Ok(&self.getSequence()[self.getSequence().len() - 1..])
    }
    pub fn getSuffixString(&self) -> HtsResult<String> {
        Ok(String::from_utf8_lossy(self.getSuffixAsArray()?).into_owned())
    }
    pub fn getAdditionalSequence(&self, source: bool) -> HtsResult<&[u8]> {
        if source {
            Ok(self.getSequence())
        } else {
            self.getSuffixAsArray()
        }
    }
    pub fn equals(&self, b: &Self) -> bool {
        std::ptr::eq(self, b)
            || (self.mergeIdenticalNodes && self.hashCode() == b.hashCode() && self.seqEquals(b))
    }
}
impl Deref for MultiDeBruijnVertex {
    type Target = BaseVertex;
    fn deref(&self) -> &BaseVertex {
        &self.base
    }
}
impl DerefMut for MultiDeBruijnVertex {
    fn deref_mut(&mut self) -> &mut BaseVertex {
        &mut self.base
    }
}
impl fmt::Display for MultiDeBruijnVertex {
    fn fmt(&self, f: &mut fmt::Formatter) -> fmt::Result {
        write!(
            f,
            "MultiDeBruijnVertex_id_{}_seq_{}",
            self.hashCode(),
            self.base
        )
    }
}
