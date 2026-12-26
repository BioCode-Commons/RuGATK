//! SAMPileupElement.java
#![allow(non_snake_case)]

#[derive(Clone, Copy)]
pub(crate) struct SAMPileupElement {
    base: u8,
    baseQuality: u8,
}

impl SAMPileupElement {
    pub(crate) fn new(base: u8, baseQuality: u8) -> Self {
        Self { base, baseQuality }
    }

    pub(crate) fn getBase(&self) -> u8 {
        self.base
    }

    pub(crate) fn getBaseQuality(&self) -> u8 {
        self.baseQuality
    }
}
