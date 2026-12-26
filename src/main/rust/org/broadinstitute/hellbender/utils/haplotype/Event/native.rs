//! Event.ofWithoutAttributes. Equality compares start and alleles within one contig.
use crate::{failure::HtsResult, queryname_sam::exception};
use ruhtsjdk::htsjdk::variant::variantcontext::{Allele, VariantContext};

#[derive(PartialEq)]
pub(super) struct Event {
    start: i32,
    reference: Allele,
    alternate: Allele,
}

impl Event {
    pub(super) fn ofWithoutAttributes(vc: &VariantContext) -> HtsResult<Self> {
        if !vc.isBiallelic() {
            return Err(exception("java.lang.IllegalArgumentException", "variant must be biallelic"));
        }
        let (reference, alternate) = Self::makeMinimalRepresentation(
            vc.getReference(), &vc.getAlternateAlleles()[0],
        )?;
        Ok(Self { start: vc.getStart(), reference, alternate })
    }

    fn makeMinimalRepresentation(reference: &Allele, alternate: &Allele) -> HtsResult<(Allele, Allele)> {
        let r = reference.getBases();
        let a = alternate.getBases();
        if r.len() <= 1 || a.len() <= 1 || r.last() != a.last() {
            return Ok((reference.clone(), alternate.clone()));
        }
        if r == a {
            return Err(exception("java.lang.IllegalArgumentException", "ref and alt alleles are identical"));
        }
        let identical = r.iter().rev().zip(a.iter().rev()).take_while(|(x, y)| x == y).count();
        let trim = |b: &[u8], is_ref| {
            Allele::create(&b[..b.len() - identical], is_ref).map_err(|e| exception(e.className(), e))
        };
        Ok((trim(r, true)?, trim(a, false)?))
    }
}
