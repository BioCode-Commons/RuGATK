//! GATK 4.7.0.0 count map for one known reference and its alternates.
#![allow(non_snake_case)]
use crate::{
    failure::HtsResult, gatk_variant_context_utils_native::pileup::chooseAlleleForRead,
    queryname_sam::exception, read_pileup::variant::Element, variant_walker::native::user,
};
use ruhtsjdk::htsjdk::variant::variantcontext::Allele;

pub(crate) struct AllelePileupCounter<'a> {
    reference: &'a Allele,
    alternates: &'a [Allele],
    minBaseQualityCutoff: i32,
    refCount: i32,
    altCounts: Vec<i32>,
}

impl<'a> AllelePileupCounter<'a> {
    pub(crate) fn new(
        reference: &'a Allele,
        alternates: &'a [Allele],
        minBaseQualityCutoff: i32,
    ) -> HtsResult<Self> {
        if reference.isSymbolic() {
            return Err(user("A symbolic reference allele was specified."));
        }
        if minBaseQualityCutoff < 0 {
            return Err(exception(
                "java.lang.IllegalArgumentException",
                "Minimum base quality must be positive or zero.",
            ));
        }
        Ok(Self {
            reference,
            alternates,
            minBaseQualityCutoff,
            refCount: 0,
            altCounts: vec![0; alternates.len()],
        })
    }
    pub(crate) fn addPileup(&mut self, pileup: &[Element<'_>]) -> HtsResult<()> {
        for pe in pileup {
            if pe.mapq == 0 || pe.mapq == 255 {
                continue;
            }
            if let Some(a) = chooseAlleleForRead(
                pe,
                self.reference,
                self.alternates,
                self.minBaseQualityCutoff,
            )? {
                let c = if a == self.reference {
                    &mut self.refCount
                } else if let Some(idx) = self.alternates.iter().position(|t| t == a) {
                    &mut self.altCounts[idx]
                } else {
                    continue;
                };
                *c = c.wrapping_add(1);
            }
        }
        Ok(())
    }
    pub(crate) fn getCount(&self, a: &Allele) -> i32 {
        if a == self.reference {
            self.refCount
        } else {
            self.alternates
                .iter()
                .position(|t| t == a)
                .map_or(0, |i| self.altCounts[i])
        }
    }
}
