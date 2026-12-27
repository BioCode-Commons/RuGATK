//! An assembled event and the key compared by the overlap annotator.
#![allow(non_snake_case)]
use crate::failure::Failure;
use crate::{failure::HtsResult, queryname_sam::exception};
use ruhtsjdk::htsjdk::variant::variantcontext::{Allele, VariantContext};
use ruhtsjdk::htsjdk::variant::variantcontext::{VariantAttribute, VariantContextBuilder};
use std::sync::Arc;

#[derive(Clone, PartialEq, Eq, Hash)]
pub(crate) struct EventKey {
    start: i32,
    reference: Allele,
    alternate: Allele,
}

impl EventKey {
    pub(crate) fn ofWithoutAttributes(vc: &VariantContext) -> HtsResult<Self> {
        if !vc.isBiallelic() {
            return Err(exception(
                "java.lang.IllegalArgumentException",
                "variant must be biallelic",
            ));
        }
        let (reference, alternate) =
            Self::makeMinimalRepresentation(vc.getReference(), &vc.getAlternateAlleles()[0])?;
        Ok(Self {
            start: vc.getStart(),
            reference,
            alternate,
        })
    }

    fn makeMinimalRepresentation(
        reference: &Allele,
        alternate: &Allele,
    ) -> HtsResult<(Allele, Allele)> {
        let r = reference.getBases();
        let a = alternate.getBases();
        if r.len() <= 1 || a.len() <= 1 || r.last() != a.last() {
            return Ok((reference.clone(), alternate.clone()));
        }
        if r == a {
            return Err(exception(
                "java.lang.IllegalArgumentException",
                "ref and alt alleles are identical",
            ));
        }
        let identical = r
            .iter()
            .rev()
            .zip(a.iter().rev())
            .take_while(|(x, y)| x == y)
            .count();
        let trim = |b: &[u8], is_ref| {
            Allele::create(&b[..b.len() - identical], is_ref)
                .map_err(|e| exception(e.className(), e))
        };
        Ok((trim(r, true)?, trim(a, false)?))
    }
}

// The assembly representation carries location and optional attributes.
// Equality, as for Java Event, uses only the key retained by the annotator.
#[derive(Clone)]
pub struct Event {
    key: EventKey,
    contig: Arc<str>,
    attributesForVariantContext: Vec<(String, String)>,
}

impl PartialEq for Event {
    fn eq(&self, other: &Self) -> bool {
        self.key == other.key
    }
}
impl Eq for Event {}
impl std::hash::Hash for Event {
    fn hash<S: std::hash::Hasher>(&self, state: &mut S) {
        std::hash::Hash::hash(&self.key, state)
    }
}

impl Event {
    pub fn new(
        contig: impl Into<Arc<str>>,
        start: i32,
        reference: &Allele,
        alternate: &Allele,
    ) -> HtsResult<Self> {
        if !reference.isReference() {
            return Err(argument("ref is not ref"));
        }
        let (reference, alternate) = EventKey::makeMinimalRepresentation(reference, alternate)?;
        Ok(Self {
            key: EventKey {
                start,
                reference,
                alternate,
            },
            contig: contig.into(),
            attributesForVariantContext: Vec::new(),
        })
    }

    pub fn ofWithoutAttributes(vc: &VariantContext) -> HtsResult<Self> {
        Ok(Self {
            key: EventKey::ofWithoutAttributes(vc)?,
            contig: vc.getContig().into(),
            attributesForVariantContext: Vec::new(),
        })
    }
    pub fn getContig(&self) -> &str {
        &self.contig
    }
    pub fn getStart(&self) -> i32 {
        self.key.start
    }
    pub fn getEnd(&self) -> i32 {
        self.key
            .start
            .wrapping_add(self.key.reference.length() as i32)
            .wrapping_sub(1)
    }
    pub fn refAllele(&self) -> &Allele {
        &self.key.reference
    }
    pub fn altAllele(&self) -> &Allele {
        &self.key.alternate
    }
    pub fn isSNP(&self) -> bool {
        self.refAllele().length() == 1 && self.altAllele().length() == 1
    }
    pub fn isIndel(&self) -> bool {
        self.refAllele().length() != self.altAllele().length() && !self.altAllele().isSymbolic()
    }
    pub fn isSimpleInsertion(&self) -> bool {
        self.refAllele().length() == 1 && self.altAllele().length() > 1
    }
    pub fn isSimpleDeletion(&self) -> bool {
        self.refAllele().length() > 1 && self.altAllele().length() == 1
    }
    pub fn isMNP(&self) -> bool {
        self.refAllele().length() > 1 && self.refAllele().length() == self.altAllele().length()
    }
    pub fn setVariantAttribute(&mut self, key: String, value: String) {
        if let Some(pair) = self
            .attributesForVariantContext
            .iter_mut()
            .find(|(name, _)| name == &key)
        {
            pair.1 = value;
        } else {
            self.attributesForVariantContext.push((key, value));
        }
    }
    pub fn convertToVariantContext(&self, source: impl Into<String>) -> HtsResult<VariantContext> {
        let mut builder = VariantContextBuilder::withLocation(
            source,
            self.getContig(),
            i64::from(self.getStart()),
            i64::from(self.getEnd()),
            vec![self.refAllele().clone(), self.altAllele().clone()],
        );
        for (key, value) in &self.attributesForVariantContext {
            builder.attribute(key, VariantAttribute::String(value.clone()));
        }
        builder.makeOwned().map_err(|e| {
            Failure(
                3,
                match e.getMessage() {
                    Some(message) => format!("{}: {message}", e.className()),
                    None => e.className().into(),
                },
            )
        })
    }
}

pub(crate) fn argument(message: &str) -> Failure {
    Failure(3, format!("java.lang.IllegalArgumentException: {message}"))
}
