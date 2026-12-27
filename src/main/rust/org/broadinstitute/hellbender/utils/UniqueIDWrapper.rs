//! Rust port of GATK 4.7.0.0 UniqueIDWrapper.java.
#![allow(non_snake_case)]

use std::sync::atomic::{AtomicI64, Ordering};

// Java's static counter is shared by all type arguments. Separate
// processes, including distributed Spark workers, have separate counters.
static COUNTER: AtomicI64 = AtomicI64::new(0);

pub struct UniqueIDWrapper<A> {
    id: i64,
    wrapped: A,
}

impl<A> UniqueIDWrapper<A> {
    pub fn new(toWrap: A) -> Self {
        Self {
            id: COUNTER.fetch_add(1, Ordering::SeqCst),
            wrapped: toWrap,
        }
    }

    pub fn getId(&self) -> i64 {
        self.id
    }

    pub fn getWrapped(&self) -> &A {
        &self.wrapped
    }
}
