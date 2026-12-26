//! Borrow an HTSJDK record, or extract only its Spark variant fields.
#![allow(non_snake_case)]

use crate::{
    gatk_variant::GATKVariant,
    minimal_variant::MinimalVariant,
    simple_interval::{IntervalError, SimpleInterval},
};
use ruhtsjdk::htsjdk::{samtools::util::Locatable, variant::variantcontext::VariantContext};
use std::fmt;

pub struct VariantContextVariantAdapter<'a> {
    variantContext: &'a VariantContext,
}

impl<'a> VariantContextVariantAdapter<'a> {
    pub fn new(vc: &'a VariantContext) -> Self {
        Self { variantContext: vc }
    }

    pub fn sparkVariantAdapter(vc: &VariantContext) -> Result<MinimalVariant, IntervalError> {
        let interval = SimpleInterval::new(Some(vc.getContig()), vc.getStart(), vc.getEnd())?;
        Ok(MinimalVariant::new(interval, vc.isSNP(), vc.isIndel()))
    }

    /// GATK 4.7.0.0 compares the final indel flags with != after the identity check.
    /// Keep this Java method separate from Rust equality traits.
    pub fn equals(&self, other: Option<&Self>) -> bool {
        let Some(that) = other else { return false };
        std::ptr::eq(self, that)
            || (self.getContig() == that.getContig()
                && self.getStart() == that.getStart()
                && self.getEnd() == that.getEnd()
                && self.isSnp() == that.isSnp()
                && self.isIndel() != that.isIndel())
    }

    /// VariantContext inherits Object.hashCode. Only the identity of the wrapped
    /// record is stable within a process. Do not persist this value.
    pub fn hashCode(&self) -> i32 {
        use std::{
            hash::{BuildHasher, RandomState},
            sync::LazyLock,
        };
        static HASH: LazyLock<RandomState> = LazyLock::new(RandomState::new);
        HASH.hash_one(std::ptr::from_ref(self.variantContext)) as i32
    }

    pub fn toString(&self) -> String {
        self.to_string()
    }
}

impl Locatable for VariantContextVariantAdapter<'_> {
    fn getContig(&self) -> Option<&str> {
        Some(self.variantContext.getContig())
    }
    fn getStart(&self) -> i32 {
        self.variantContext.getStart()
    }
    fn getEnd(&self) -> i32 {
        self.variantContext.getEnd()
    }
}

impl GATKVariant for VariantContextVariantAdapter<'_> {
    fn isSnp(&self) -> bool {
        self.variantContext.isSNP()
    }
    fn isIndel(&self) -> bool {
        self.variantContext.isIndel()
    }
}

impl fmt::Display for VariantContextVariantAdapter<'_> {
    fn fmt(&self, f: &mut fmt::Formatter<'_>) -> fmt::Result {
        write!(
            f,
            "VariantContextVariantAdapter -- interval({}:{}-{}), snp({}), indel({})",
            self.variantContext.getContig(),
            self.getStart(),
            self.getEnd(),
            self.isSnp(),
            self.isIndel()
        )
    }
}
