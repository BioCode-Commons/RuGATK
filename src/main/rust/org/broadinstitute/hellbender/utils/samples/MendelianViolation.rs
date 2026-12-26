//! Complete-trio checks used by SelectVariants.
#![allow(non_snake_case)]
use crate::{
    failure::HtsResult, queryname_sam::exception, sample_db::{SampleDB, Trio},
    variant_walker_base_native::internal,
};
use ruhtsjdk::htsjdk::variant::variantcontext::{Genotype, VariantContext};
use std::collections::BTreeSet;

pub(crate) struct MendelianViolation {
    minGenotypeQuality: f64,
    trios: Vec<Trio>,
}

impl MendelianViolation {
    pub(crate) fn new(db: &SampleDB, samples: &[String], threshold: f64) -> HtsResult<Self> {
        // Membership is fixed over the traversal. Only the child's ID has to
        // be selected. Its parents are looked up on the unmodified input site.
        let ids = samples.iter().map(String::as_str).collect::<BTreeSet<_>>();
        let mut trios = Vec::new();
        for family in db.getFamilies(Some(&ids)).into_values() {
            for child in family {
                if let Some((mom, dad)) = db.getParents(child) {
                    trios.push(Trio::new(mom, dad, child)?);
                }
            }
        }
        Ok(Self { minGenotypeQuality: threshold, trios })
    }

    pub(crate) fn countFamilyViolations(&self, vc: &VariantContext) -> HtsResult<usize> {
        let mut violations = 0;
        for trio in &self.trios {
            violations += usize::from(self.updateViolations(vc, trio)?);
        }
        Ok(violations)
    }

    fn updateViolations(&self, vc: &VariantContext, trio: &Trio) -> HtsResult<bool> {
        Ok(matches!(classifyFamily(vc, trio, self.minGenotypeQuality, true)?,
            FamilyCall::Called { violation: true, .. }))
    }
}

pub(crate) fn isViolation(mom: &Genotype, dad: &Genotype, child: &Genotype) -> HtsResult<bool> {
    if child.isNoCall() || (mom.isHomRef() && dad.isHomRef() && child.isHomRef()) {
        return Ok(false);
    }
    if !mom.isCalled() {
        return Ok((dad.isHomRef() && child.isHomVar()) || (dad.isHomVar() && child.isHomRef()));
    }
    if !dad.isCalled() {
        return Ok((mom.isHomRef() && child.isHomVar()) || (mom.isHomVar() && child.isHomRef()));
    }
    let c = child.getAlleles();
    let allele = |i: usize| c.get(i).ok_or_else(|| exception(
        "java.lang.IndexOutOfBoundsException",
        format!("Index {i} out of bounds for length {}", c.len()),
    ));
    let m = mom.getAlleles();
    let d = dad.getAlleles();
    let first = allele(0)?;
    Ok(!((m.contains(first) && d.contains(allele(1)?))
        || (m.contains(allele(1)?) && d.contains(first))))
}

// The two callers differ on a single uncalled parent. A missing genotype
// entry (as opposed to a no-call) is skipped entirely by both tools.
pub(crate) enum FamilyCall<'a> {
    Missing,
    NoCall,
    LowQual,
    Called { mom: &'a Genotype, dad: &'a Genotype, child: &'a Genotype, violation: bool },
}

pub(crate) fn classifyFamily<'a>(
    vc: &'a VariantContext,
    trio: &Trio,
    minGenotypeQuality: f64,
    allCalledOnly: bool,
) -> HtsResult<FamilyCall<'a>> {
    let (Some(mom), Some(dad), Some(child)) = (
        vc.getGenotype(trio.getMaternalID()).map_err(internal)?,
        vc.getGenotype(trio.getPaternalID()).map_err(internal)?,
        vc.getGenotype(trio.getChildID()).map_err(internal)?,
    ) else { return Ok(FamilyCall::Missing) };
    if !child.isCalled() || (!mom.isCalled() && !dad.isCalled())
        || (allCalledOnly && (!mom.isCalled() || !dad.isCalled())) {
        return Ok(FamilyCall::NoCall);
    }
    if minGenotypeQuality > 0.
        && [mom, dad, child].iter().any(|g| f64::from(g.getGQ()) < minGenotypeQuality) {
        return Ok(FamilyCall::LowQual);
    }
    Ok(FamilyCall::Called { mom, dad, child, violation: isViolation(mom, dad, child)? })
}
