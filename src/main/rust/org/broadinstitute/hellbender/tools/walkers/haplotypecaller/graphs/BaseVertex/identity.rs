//! A graph vertex keeps its own identity even when its sequence equals
//! another vertex's. Sharing a SeqVertex preserves that identity.
use crate::failure::{Failure, HtsResult};
use std::sync::atomic::{AtomicU64, Ordering};

/// IDs are private to graph operations. They are never used to order
/// vertices, break alignment ties or reproduce a JVM identity hash.
#[derive(Default)]
pub struct GraphContext {
    remaining: std::ops::Range<u64>,
}

impl GraphContext {
    fn nextKey(&mut self) -> HtsResult<u64> {
        if let Some(id) = self.remaining.next() {
            return Ok(id);
        }
        const BATCH: u64 = 4096;
        static NEXT: AtomicU64 = AtomicU64::new(1);
        let first = NEXT
            .try_update(Ordering::Relaxed, Ordering::Relaxed, |id| {
                id.checked_add(BATCH)
            })
            .map_err(|_| Failure(3, "Exhausted graph vertex identities".into()))?;
        self.remaining = first + 1..first + BATCH;
        Ok(first)
    }
}
#[derive(Clone)]
pub(crate) struct Identity {
    pub key: u64,
    pub hash: i32,
}
pub(crate) struct GraphObjects;
impl GraphObjects {
    pub fn new(_: &mut GraphContext) -> HtsResult<Self> {
        Ok(Self)
    }
    pub fn identity(&self, context: &mut GraphContext) -> HtsResult<Identity> {
        let key = context.nextKey()?;
        Ok(Identity {
            key,
            hash: key as i32,
        })
    }
}
