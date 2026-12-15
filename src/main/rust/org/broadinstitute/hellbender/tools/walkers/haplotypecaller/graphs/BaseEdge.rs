//! Multiplicity and reference membership of an assembly edge.
#![allow(non_snake_case)]
use crate::{kmer::invalid, reference_types::HtsResult};
use std::{cmp::Ordering, fmt};
#[derive(Clone)]
pub struct BaseEdge {
    multiplicity: i32,
    isRef: bool,
}
impl BaseEdge {
    pub fn new(isRef: bool, multiplicity: i32) -> HtsResult<Self> {
        if multiplicity < 0 {
            return Err(invalid(format!(
                "multiplicity must be >= 0 but got {multiplicity}"
            )));
        }
        Ok(Self {
            multiplicity,
            isRef,
        })
    }
    pub fn copy(&self) -> HtsResult<Self> {
        Self::new(self.isRef, self.multiplicity)
    }
    pub fn getMultiplicity(&self) -> i32 {
        self.multiplicity
    }
    pub fn getDotLabel(&self) -> String {
        self.multiplicity.to_string()
    }
    pub fn incMultiplicity(&mut self, incr: i32) -> HtsResult<()> {
        if incr < 0 {
            return Err(invalid(format!("incr must be >= 0 but got {incr}")));
        }
        self.multiplicity = self.multiplicity.wrapping_add(incr);
        Ok(())
    }
    pub fn getPruningMultiplicity(&self) -> i32 {
        self.multiplicity
    }
    pub fn setMultiplicity(&mut self, value: i32) -> HtsResult<()> {
        // GATK validates the existing field before assignment.
        if self.multiplicity < 0 {
            return Err(invalid("multiplicity must be >= 0"));
        }
        self.multiplicity = value;
        Ok(())
    }
    pub fn isRef(&self) -> bool {
        self.isRef
    }
    pub fn setIsRef(&mut self, v: bool) {
        self.isRef = v
    }
    pub fn edgeMultiplicityOrder(a: &Self, b: &Self) -> Ordering {
        b.multiplicity.cmp(&a.multiplicity)
    }
    pub fn add(&mut self, edge: &BaseEdge) -> &mut Self {
        self.multiplicity = self.multiplicity.wrapping_add(edge.multiplicity);
        self.isRef |= edge.isRef;
        self
    }
    pub fn makeOREdge<'a>(
        edges: impl IntoIterator<Item = &'a Self>,
        multiplicity: i32,
    ) -> HtsResult<Self> {
        Self::new(edges.into_iter().any(Self::isRef), multiplicity)
    }
}
impl fmt::Display for BaseEdge {
    fn fmt(&self, f: &mut fmt::Formatter) -> fmt::Result {
        write!(
            f,
            "BaseEdge{{multiplicity={}, isRef={}}}",
            self.multiplicity, self.isRef
        )
    }
}
