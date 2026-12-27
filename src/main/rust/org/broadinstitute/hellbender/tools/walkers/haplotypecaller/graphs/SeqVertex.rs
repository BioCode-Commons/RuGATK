//! Distinct occurrences of identical sequences are separate graph vertices.
#![allow(non_snake_case)]
use crate::base_vertex::GraphContext;
use crate::{
    base_vertex::{BaseVertex, GraphObjects, Identity},
    failure::HtsResult,
};
#[cfg(feature = "htsjdk-jni")]
use jni::objects::JObject;
use std::{
    fmt,
    ops::{Deref, DerefMut},
    rc::Rc,
};
pub struct SeqVertex {
    base: BaseVertex,
    identity: Identity,
}
impl SeqVertex {
    pub fn new(env: &mut GraphContext, sequence: Rc<[u8]>) -> HtsResult<Self> {
        let objects = GraphObjects::new(env)?;
        Self::newIn(env, &objects, sequence)
    }
    pub(crate) fn newIn(
        env: &mut GraphContext,
        objects: &GraphObjects,
        sequence: Rc<[u8]>,
    ) -> HtsResult<Self> {
        Ok(Self {
            base: BaseVertex::new(sequence),
            identity: objects.identity(env)?,
        })
    }
    // JGraphT graph clones retain the original vertex identities.
    pub(crate) fn sharedKey(&self) -> Self {
        Self {
            base: self.base.clone(),
            identity: self.identity.clone(),
        }
    }
    pub fn getId(&self) -> i32 {
        self.hashCode()
    }
    pub fn hashCode(&self) -> i32 {
        self.identity.hash
    }
    #[cfg(not(feature = "htsjdk-jni"))]
    pub(crate) fn key(&self) -> u64 {
        self.identity.key
    }
    #[cfg(feature = "htsjdk-jni")]
    pub(crate) fn key(&self) -> &JObject<'static> {
        self.identity.object()
    }
    pub fn withoutSuffix(&self, env: &mut GraphContext, suffix: &[u8]) -> HtsResult<Option<Self>> {
        self.withoutPrefixAndSuffix(env, &[], suffix)
    }
    pub fn withoutPrefixAndSuffix(
        &self,
        env: &mut GraphContext,
        prefix: &[u8],
        suffix: &[u8],
    ) -> HtsResult<Option<Self>> {
        let end = self.getSequence().len().saturating_sub(suffix.len());
        if end <= prefix.len() {
            return Ok(None);
        }
        Self::new(env, Rc::from(&self.getSequence()[prefix.len()..end])).map(Some)
    }
}
impl PartialEq for SeqVertex {
    fn eq(&self, other: &Self) -> bool {
        #[cfg(feature = "htsjdk-jni")]
        {
            self.key().as_raw() == other.key().as_raw()
        }
        #[cfg(not(feature = "htsjdk-jni"))]
        {
            self.key() == other.key()
        }
    }
}
impl Eq for SeqVertex {}
impl Deref for SeqVertex {
    type Target = BaseVertex;
    fn deref(&self) -> &BaseVertex {
        &self.base
    }
}
impl DerefMut for SeqVertex {
    fn deref_mut(&mut self) -> &mut BaseVertex {
        &mut self.base
    }
}
impl fmt::Display for SeqVertex {
    fn fmt(&self, f: &mut fmt::Formatter) -> fmt::Result {
        write!(f, "SeqVertex_id_{}_seq_{}", self.hashCode(), self.base)
    }
}
