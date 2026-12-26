//! INFO annotations for possible de novo mutations in complete trios.
#![allow(non_snake_case)]
use crate::{
    failure::HtsResult,
    gatk_vcf_constants::{HI_CONF_DENOVO_KEY, LO_CONF_DENOVO_KEY},
    mendelian_violation::isViolation,
    pedigree_annotation_native::contextHasTrioGQs,
    sample_db::Trio,
    variant_walker_base_native::internal,
};
use ruhtsjdk::htsjdk::variant::variantcontext::{VariantAttribute as Value, VariantContext};

const HI_GQ_THRESHOLD: i32 = 20;
const LO_GQ_THRESHOLD: i32 = 10;
const PERCENT_OF_SAMPLES_CUTOFF: f64 = 0.001;
const FLAT_NUMBER_OF_SAMPLES_CUTOFF: f64 = 4.;

pub(crate) struct PossibleDeNovo {
    pub parentGQThreshold: i32,
    pub depthThreshold: i32,
}

impl PossibleDeNovo {
    pub const fn getKeyNames() -> [&'static str; 2] {
        [HI_CONF_DENOVO_KEY, LO_CONF_DENOVO_KEY]
    }

    pub fn annotate(&self, vc: &VariantContext, trios: &[Trio], out: &mut Vec<(&'static str, Value)>) -> HtsResult<()> {
        if trios.is_empty() { return Ok(()); }
        let mut high = Vec::new();
        let mut low = Vec::new();
        if vc.isBiallelic() {
            for trio in trios {
                let Some([mom, dad, child]) = contextHasTrioGQs(vc, trio)? else { continue };
                if !child.isCalled() || !mom.isCalled() || !dad.isCalled()
                    || !isViolation(mom, dad, child)? || !mom.isHomRef() || !dad.isHomRef() || !child.isHet() {
                    continue;
                }
                if child.getGQ() >= HI_GQ_THRESHOLD
                    && mom.getGQ() >= self.parentGQThreshold && dad.getGQ() >= self.parentGQThreshold
                    && child.getDP() >= self.depthThreshold
                    && mom.getDP() >= self.depthThreshold && dad.getDP() >= self.depthThreshold {
                    high.push(Value::from(trio.getChildID()));
                } else if child.getGQ() >= LO_GQ_THRESHOLD && mom.getGQ() > 0 && dad.getGQ() > 0 {
                    low.push(Value::from(trio.getChildID()));
                }
            }
        }
        let cutoff = FLAT_NUMBER_OF_SAMPLES_CUTOFF.max(f64::from(vc.getNSamples()) * PERCENT_OF_SAMPLES_CUTOFF);
        let alt = vc.getAlternateAllele(0).map_err(internal)?;
        let count = vc.getCalledChrCountForAllele(alt).map_err(internal)?;
        if f64::from(count) < cutoff {
            if !high.is_empty() { out.push((HI_CONF_DENOVO_KEY, Value::List(high))); }
            if !low.is_empty() { out.push((LO_CONF_DENOVO_KEY, Value::List(low))); }
        }
        Ok(())
    }
}
