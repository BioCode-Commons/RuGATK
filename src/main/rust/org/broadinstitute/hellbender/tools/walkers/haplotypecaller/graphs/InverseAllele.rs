//! A tagged view of a RuHTSJDK allele. Unwrapping returns the exact original
//! object and ignores the reference flag supplied for the second operation.
#![allow(non_snake_case, non_upper_case_globals)]

use crate::failure::{Failure, HtsResult};
use ruhtsjdk::htsjdk::variant::variantcontext::Allele;
use rupicard_jdk::java::lang::object::{JavaEq, JavaHash};

#[derive(Clone, Debug)]
pub struct InverseAllele<'a> {
    internalAllele: &'a Allele,
    // The superclass stores unprefixed bases with its own reference flag.
    // A plain value has no wrapper and uses internalAllele directly.
    base: Option<Allele>,
}

impl<'a> From<&'a Allele> for InverseAllele<'a> {
    fn from(allele: &'a Allele) -> Self {
        Self { internalAllele: allele, base: None }
    }
}

impl<'a> InverseAllele<'a> {
    pub const serialVersionUID: i64 = 1;

    pub fn ofChecked(allele: Option<&Self>, refFlag: bool) -> HtsResult<Self> {
        allele.ok_or_else(|| Failure(3, concat!(
            "java.lang.NullPointerException: Cannot invoke ",
            "\"htsjdk.variant.variantcontext.Allele.getBases()\" because \"allele\" is null"
        ).into()))?.of(refFlag)
    }

    pub fn of(&self, refFlag: bool) -> HtsResult<Self> {
        if self.base.is_some() {
            return Ok(Self::from(self.internalAllele));
        }
        // The Java constructor calls SimpleAllele(byte[], boolean) directly,
        // including its handling of an empty array. Do not use Allele.create.
        let base = Allele::new(self.internalAllele.getBases(), refFlag)
            .map_err(|e| Failure(3, format!("{}: {}", e.className(), e.getMessage())))?;
        Ok(Self { internalAllele: self.internalAllele, base: Some(base) })
    }

    pub fn allele(&self) -> &Allele {
        self.base.as_ref().unwrap_or(self.internalAllele)
    }

    pub fn isInverse(&self) -> bool {
        self.base.is_some()
    }

    pub fn isReference(&self) -> bool {
        self.allele().isReference()
    }

    pub fn getBases(&self) -> Vec<u8> {
        if self.isInverse() {
            self.getDisplayString().into_bytes()
        } else {
            self.internalAllele.getBases().to_vec()
        }
    }

    pub fn getDisplayBases(&self) -> &[u8] {
        self.allele().getDisplayBases()
    }

    pub fn isSymbolic(&self) -> bool {
        self.isInverse() || self.internalAllele.isSymbolic()
    }

    pub fn getDisplayString(&self) -> String {
        match &self.base {
            Some(base) => format!("~{}", base.getDisplayString()),
            None => self.internalAllele.getDisplayString(),
        }
    }

    pub fn getBaseString(&self) -> String {
        if self.isInverse() {
            self.getDisplayString()
        } else {
            self.internalAllele.getBaseString()
        }
    }

    pub fn toString(&self) -> String {
        self.to_string()
    }

    /// The two-argument overload is inherited unchanged from SimpleAllele.
    pub fn equalsWithReferenceState(&self, other: &InverseAllele<'_>, ignoreRefState: bool) -> bool {
        self.allele().equalsWithReferenceState(other.allele(), ignoreRefState)
    }

    /// The Object overload checks the class only when the receiver is an
    /// inverse. Equality across these two classes can be asymmetric, so this
    /// wrapper deliberately does not implement Rust's PartialEq or Eq.
    pub fn equals(&self, other: Option<&InverseAllele<'_>>) -> bool {
        let Some(other) = other else { return false };
        if self.isInverse() {
            other.isInverse()
                && self.equalsWithReferenceState(other, false)
                && self.internalAllele.equals(other.internalAllele)
        } else {
            self.equalsWithReferenceState(other, false)
        }
    }

    pub fn hashCode(&self) -> i32 {
        match &self.base {
            Some(base) => base.hashCode().wrapping_mul(31).wrapping_add(self.internalAllele.hashCode()),
            None => self.internalAllele.hashCode(),
        }
    }
}

impl std::fmt::Display for InverseAllele<'_> {
    fn fmt(&self, f: &mut std::fmt::Formatter<'_>) -> std::fmt::Result {
        if self.isInverse() {
            f.write_str("~")?;
        }
        std::fmt::Display::fmt(self.allele(), f)
    }
}

impl JavaHash for InverseAllele<'_> {
    fn java_hash(&self) -> i32 {
        self.hashCode()
    }
}

impl JavaEq for InverseAllele<'_> {
    fn java_equals(&self, other: &Self) -> bool {
        self.equals(Some(other))
    }
}
