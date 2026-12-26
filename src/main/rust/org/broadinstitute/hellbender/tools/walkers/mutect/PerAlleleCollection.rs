//! Values for alternate alleles and, optionally, a single reference allele.
#![allow(non_snake_case, non_camel_case_types)]
use crate::{failure::HtsResult, queryname_sam::exception, variant_walker_base_native::internal};
use ruhtsjdk::htsjdk::variant::variantcontext::Allele;
use rupicard_jdk::java::{
    lang::object::{JavaEq, JavaHash},
    util::hash_map::HashMap,
};

#[derive(Clone, Copy, PartialEq, Eq)]
pub enum Type {
    ALT_ONLY,
    REF_AND_ALT,
}

struct Key(Allele);
impl JavaHash for Key {
    fn java_hash(&self) -> i32 {
        self.0.hashCode()
    }
}
impl JavaEq for Key {
    fn java_equals(&self, other: &Self) -> bool {
        self.0 == other.0
    }
}

pub struct PerAlleleCollection<X> {
    kind: Type,
    reference: Option<(Allele, X)>,
    altAlleleValueMap: HashMap<Key, X>,
}
fn argument(message: &str) -> crate::failure::Failure {
    exception("java.lang.IllegalArgumentException", message)
}
fn state(message: &str) -> crate::failure::Failure {
    exception("java.lang.IllegalStateException", message)
}

impl<X: Copy> PerAlleleCollection<X> {
    pub fn new(kind: Type) -> Self {
        Self {
            kind,
            reference: None,
            altAlleleValueMap: HashMap::new(),
        }
    }
    pub fn set(&mut self, allele: &Allele, value: X) -> HtsResult<()> {
        if allele.isReference() {
            if self.kind == Type::ALT_ONLY {
                return Err(argument(
                    "Collection stores values for alternate alleles only",
                ));
            }
            self.setRef(allele, value)
        } else {
            self.setAlt(allele, value)
        }
    }
    pub fn setAll(
        &mut self,
        alleles: &[Allele],
        mut function: impl FnMut(&Allele) -> HtsResult<X>,
    ) -> HtsResult<()> {
        for a in alleles {
            self.set(a, function(a)?)?;
        }
        Ok(())
    }
    pub fn setRef(&mut self, allele: &Allele, value: X) -> HtsResult<()> {
        // The Java overload setRef itself does not test the collection type.
        if !allele.isReference() {
            return Err(argument("setting non-reference allele as reference"));
        }
        if self.reference.is_some() {
            return Err(argument("Resetting the reference allele not permitted"));
        }
        self.reference = Some((allele.clone(), value));
        Ok(())
    }
    pub fn setAlt(&mut self, allele: &Allele, value: X) -> HtsResult<()> {
        if !allele.isNonReference() {
            return Err(argument("Setting reference allele as alt"));
        }
        self.altAlleleValueMap
            .put(Key(allele.clone()), value)
            .map_err(internal)?;
        Ok(())
    }
    pub fn get(&self, allele: &Allele) -> HtsResult<X> {
        if allele.isNonReference() {
            return self.getAlt(allele);
        }
        let (reference, _) = self
            .reference
            .as_ref()
            .ok_or_else(|| exception("java.util.NoSuchElementException", "No value present"))?;
        if reference != allele {
            return Err(argument(
                "Requested ref allele does not match the stored ref allele",
            ));
        }
        self.getRef()
    }
    pub fn getRef(&self) -> HtsResult<X> {
        if self.kind == Type::ALT_ONLY {
            return Err(state("Collection does not hold the REF allele"));
        }
        self.reference
            .as_ref()
            .map(|x| x.1)
            .ok_or_else(|| state("Collection's ref allele has not been set yet"))
    }
    pub fn getAlt(&self, allele: &Allele) -> HtsResult<X> {
        if !allele.isNonReference() {
            return Err(argument("allele is not an alt allele"));
        }
        self.altAlleleValueMap
            .get(&Key(allele.clone()))
            .map_err(internal)?
            .copied()
            .ok_or_else(|| argument("Requested alt allele is not in the collection"))
    }
    pub fn asDoubleArray(&self, allelesInOrder: &[Allele]) -> HtsResult<Vec<f64>>
    where
        X: Into<f64>,
    {
        allelesInOrder
            .iter()
            .map(|a| self.get(a).map(Into::into))
            .collect()
    }
    pub fn getAltAlleles(&self) -> HtsResult<impl ExactSizeIterator<Item = &Allele> + '_> {
        Ok(self
            .altAlleleValueMap
            .keySet()
            .map_err(internal)?
            .map(|k| &k.0))
    }
    pub fn getRefAllele(&self) -> HtsResult<&Allele> {
        self.reference
            .as_ref()
            .map(|x| &x.0)
            .ok_or_else(|| argument("no ref allele"))
    }
}
