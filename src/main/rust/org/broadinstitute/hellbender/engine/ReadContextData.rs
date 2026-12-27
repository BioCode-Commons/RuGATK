//! Reference and variant data associated with an individual read.
#![allow(non_snake_case)]

use crate::{
    failure::{Failure, HtsResult},
    gatk_variant::GATKVariant,
    minimal_variant::MinimalVariant,
    utils_reference_bases_native::{ReferenceBases, ReferenceStorage},
    variant_context_variant_adapter::VariantContextVariantAdapter,
};
use ruhtsjdk::htsjdk::samtools::reference::ReferenceSequence;
use std::{borrow::Cow, fmt::{self, Write}};

/// The two implementations of GATKVariant have distinct Java Object methods.
/// Keep the original references so adapter identity is preserved.
#[derive(Clone, Copy)]
pub enum VariantRef<'a> {
    Minimal(&'a MinimalVariant),
    Adapter(&'a VariantContextVariantAdapter<'a>),
}

impl<'a> VariantRef<'a> {
    pub fn asVariant(self) -> &'a dyn GATKVariant {
        match self {
            Self::Minimal(v) => v,
            Self::Adapter(v) => v,
        }
    }

    fn equals(self, that: Self) -> bool {
        match (self, that) {
            (Self::Minimal(a), Self::Minimal(b)) => a.equals(Some(b)),
            (Self::Adapter(a), Self::Adapter(b)) => a.equals(Some(b)),
            _ => false,
        }
    }

    fn hashCode(self) -> i32 {
        match self {
            Self::Minimal(v) => v.hashCode(),
            // The wrapped VariantContext has a process-local identity hash.
            Self::Adapter(v) => v.hashCode(),
        }
    }
}

impl fmt::Display for VariantRef<'_> {
    fn fmt(&self, f: &mut fmt::Formatter<'_>) -> fmt::Result {
        match self {
            Self::Minimal(v) => fmt::Display::fmt(v, f),
            Self::Adapter(v) => fmt::Display::fmt(v, f),
        }
    }
}

pub struct ReadContextData<'a, B: ReferenceStorage = ReferenceSequence> {
    referenceBases: Option<&'a ReferenceBases<'a, B>>,
    variants: Option<Cow<'a, [Option<VariantRef<'a>>]>>,
}

impl<'a, B: ReferenceStorage> ReadContextData<'a, B> {
    /// List overload. Preserve both the original list and a null list.
    pub fn new(
        referenceBases: Option<&'a ReferenceBases<'a, B>>,
        variants: Option<&'a [Option<VariantRef<'a>>]>,
    ) -> Self {
        Self { referenceBases, variants: variants.map(Cow::Borrowed) }
    }

    /// Iterable overload. Materialize the encounter order once, without
    /// cloning variant records or the bases of the reference.
    pub fn fromIterable(
        referenceBases: Option<&'a ReferenceBases<'a, B>>,
        variants: impl IntoIterator<Item = Option<VariantRef<'a>>>,
    ) -> Self {
        Self {
            referenceBases,
            variants: Some(Cow::Owned(variants.into_iter().collect())),
        }
    }

    pub fn getOverlappingReferenceBases(&self) -> Option<&'a ReferenceBases<'a, B>> {
        self.referenceBases
    }

    pub fn getOverlappingVariants(&self) -> Option<&[Option<VariantRef<'a>>]> {
        self.variants.as_deref()
    }

    fn reference(&self, method: &str) -> HtsResult<&'a ReferenceBases<'a, B>> {
        self.referenceBases.ok_or_else(|| Failure(3, format!(
            r#"java.lang.NullPointerException: Cannot invoke "org.broadinstitute.hellbender.utils.reference.ReferenceBases.{method}" because "this.referenceBases" is null"#
        )))
    }

    fn list(&self, method: &str) -> HtsResult<&[Option<VariantRef<'a>>]> {
        self.getOverlappingVariants().ok_or_else(|| Failure(3, format!(
            r#"java.lang.NullPointerException: Cannot invoke "java.util.List.{method}" because "this.variants" is null"#
        )))
    }

    pub fn equals(&self, other: Option<&Self>) -> HtsResult<bool> {
        let Some(that) = other else { return Ok(false) };
        if std::ptr::eq(self, that) {
            return Ok(true);
        }
        let a = self.reference("equals(Object)")?;
        let Some(b) = that.referenceBases else { return Ok(false) };
        if !std::ptr::eq(a, b) && (a.as_ref() != b.as_ref() || a.getInterval() != b.getInterval()) {
            return Ok(false);
        }
        let left = self.list("equals(Object)")?;
        let Some(right) = that.getOverlappingVariants() else { return Ok(false) };
        Ok(std::ptr::eq(left, right) || (left.len() == right.len()
            && left.iter().zip(right).all(|(&x, &y)| match (x, y) {
                (Some(v), Some(w)) => v.equals(w),
                (None, None) => true,
                _ => false,
            })))
    }

    pub fn hashCode(&self) -> HtsResult<i32> {
        let reference = self.reference("hashCode()")?;
        // ReferenceBases combines Arrays.hashCode(byte[]) and the interval.
        // Java promotes each byte to a signed int before addition.
        let bytes = reference.as_ref().iter().fold(1i32, |h, &b| {
            h.wrapping_mul(31).wrapping_add(i32::from(b as i8))
        });
        let bases = bytes.wrapping_mul(31).wrapping_add(reference.getInterval().hashCode());
        let variants = self.list("hashCode()")?.iter().fold(1i32, |h, &v| {
            h.wrapping_mul(31).wrapping_add(v.map_or(0, VariantRef::hashCode))
        });
        Ok(bases.wrapping_mul(31).wrapping_add(variants))
    }

    pub fn toString(&self) -> HtsResult<String> {
        let variants = self.list("iterator()")?;
        let reference = self.reference("toString()")?;
        let mut text = String::from("ReadContextData{referenceBases=ReferenceBases{bases=[");
        for (i, &byte) in reference.as_ref().iter().enumerate() {
            if i != 0 {
                text.push_str(", ");
            }
            write!(text, "{}", byte as i8).unwrap();
        }
        write!(text, "], interval={}}}, variants=<", reference.getInterval()).unwrap();
        // The Java builder retains a comma after the last variant.
        for variant in variants {
            match variant {
                Some(v) => write!(text, "{v},").unwrap(),
                None => text.push_str("null,"),
            }
        }
        text.push_str(">}");
        Ok(text)
    }
}
