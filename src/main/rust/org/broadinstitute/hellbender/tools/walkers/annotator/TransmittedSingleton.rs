//! TransmittedSingleton.java in the pedigree annotation path.
#![allow(non_snake_case)]
use crate::{
    failure::HtsResult,
    gatk_vcf_constants::{TRANSMITTED_SINGLETON, NON_TRANSMITTED_SINGLETON},
    pedigree_annotation_native::contextHasTrioGQs,
    sample_db::Trio,
    variant_walker_base_native::internal,
};
use ruhtsjdk::htsjdk::variant::variantcontext::{VariantAttribute as Value, VariantContext};

const HI_GQ_THRESHOLD: i32 = 20;
const HI_DP_THRESHOLD: i32 = 20;
const CALL_RATE_THRESHOLD: f64 = 0.90;

pub(crate) const fn getKeyNames() -> [&'static str; 2] {
    [TRANSMITTED_SINGLETON, NON_TRANSMITTED_SINGLETON]
}

pub(crate) fn annotate(vc: &VariantContext, trios: &[Trio], out: &mut Vec<(&'static str, Value)>) -> HtsResult<()> {
    if !vc.isBiallelic() || trios.is_empty() { return Ok(()); }
    let highQualCalls = vc.getGenotypes().iterator().map_err(internal)?
        .filter(|gt| gt.getGQ() > HI_GQ_THRESHOLD).count();
    if highQualCalls as f64 / f64::from(vc.getNSamples()) < CALL_RATE_THRESHOLD {
        return Ok(());
    }
    let mut transmitted = Vec::new();
    let mut nonTransmitted = Vec::new();
    for trio in trios {
        let Some([mom, dad, child]) = contextHasTrioGQs(vc, trio)? else { continue };
        // GATK 4.7.0.0 reads childDP for all three depth predicates. The
        // one-parent check is applied only to the transmitted case.
        if child.getDP() < HI_DP_THRESHOLD { continue; }
        let count = vc.getAttributeAsInt("AC", 0).map_err(internal)?;
        if child.getGQ() < HI_GQ_THRESHOLD || mom.getGQ() < HI_GQ_THRESHOLD || dad.getGQ() < HI_GQ_THRESHOLD {
            continue;
        }
        let oneParentHasAllele = (mom.isHet() && dad.isHomRef()) || (mom.isHomRef() && dad.isHet());
        let id = if mom.isHet() { trio.getMaternalID() } else { trio.getPaternalID() };
        if count == 2 && child.isHet() && oneParentHasAllele {
            transmitted.push(Value::from(id));
        }
        if count == 1 && child.isHomRef() {
            nonTransmitted.push(Value::from(id));
        }
    }
    if !transmitted.is_empty() { out.push((TRANSMITTED_SINGLETON, Value::List(transmitted))); }
    if !nonTransmitted.is_empty() { out.push((NON_TRANSMITTED_SINGLETON, Value::List(nonTransmitted))); }
    Ok(())
}
