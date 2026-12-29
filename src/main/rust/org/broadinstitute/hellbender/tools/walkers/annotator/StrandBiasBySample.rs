//! Per-sample FORMAT/SB. The likelihood table uses ref-forward,
//! ref-reverse, alt-forward, alt-reverse order.
#![allow(non_snake_case)]
use crate::{
    failure::{Failure, HtsResult},
    gatk_vcf_constants::STRAND_BIAS_BY_SAMPLE_KEY,
};
use ruhtsjdk::htsjdk::variant::variantcontext::{
    Genotype, GenotypeBuilder, VariantAttribute, VariantContext,
};

pub fn getContingencyArray(table: [i32; 4]) -> VariantAttribute {
    VariantAttribute::List(table.into_iter().map(VariantAttribute::Integer).collect())
}

#[derive(Default)]
pub struct StrandBiasBySample {
    droppedElementLogged: bool,
}

impl StrandBiasBySample {
    pub fn annotate(
        &mut self,
        vc: &VariantContext,
        g: &Genotype,
        gb: &mut GenotypeBuilder,
        likelihoods: Option<impl FnOnce() -> HtsResult<[i32; 4]>>,
        warn: &mut impl FnMut(&str),
    ) -> HtsResult<()> {
        if g.hasExtendedAttribute(STRAND_BIAS_BY_SAMPLE_KEY) && likelihoods.is_none() {
            return Ok(());
        }
        let missing = likelihoods.is_none();
        let Some(table) = likelihoods.filter(|_| g.isCalled()) else {
            if !self.droppedElementLogged {
                warn(&crate::annotation_utils_native::generateMissingDataWarning(
                    vc, g, !missing,
                ));
                self.droppedElementLogged = true;
            }
            return Ok(());
        };
        gb.attribute(STRAND_BIAS_BY_SAMPLE_KEY, getContingencyArray(table()?))
            .map_err(|e| Failure(3, e.to_string()))?;
        Ok(())
    }
}
