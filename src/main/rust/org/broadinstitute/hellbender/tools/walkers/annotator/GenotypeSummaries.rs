//! GenotypeSummaries using RuPicard's Commons Math batch mean and variance.
use super::{
    info_field_annotation::{Fields, InfoFieldAnnotation},
    variant_annotation::VariantAnnotation,
    internal, HtsResult, ReferenceContext, VC,
};
use crate::{
    annotation_utils_native::formatTwoDecimals,
    gatk_vcf_constants::{GQ_MEAN_KEY, GQ_STDEV_KEY, NOCALL_CHROM_KEY},
};
use commons_math::inference::{Mean, Variance};
use rupicard_jdk::java::lang::math::sqrt;

#[derive(Default)]
pub(super) struct GenotypeSummaries {
    qualities: Vec<f64>,
}

impl VariantAnnotation for GenotypeSummaries {
    fn getKeyNames(&self) -> &'static [&'static str] {
        &[NOCALL_CHROM_KEY, GQ_MEAN_KEY, GQ_STDEV_KEY]
    }
}

impl InfoFieldAnnotation for GenotypeSummaries {
    fn annotate(&mut self, _: Option<&mut ReferenceContext>, vc: &VC, info: &mut Fields) -> HtsResult<()> {
        if !vc.hasGenotypes() { return Ok(()); }
        info.push((NOCALL_CHROM_KEY, vc.getNoCallCount().map_err(internal)?.into()));
        self.qualities.clear();
        for genotype in vc.getGenotypes().iterator().map_err(internal)? {
            if genotype.hasGQ() { self.qualities.push(f64::from(genotype.getGQ())); }
        }
        if !self.qualities.is_empty() {
            let mean = Mean::evaluate(&self.qualities);
            info.push((GQ_MEAN_KEY, formatTwoDecimals(mean).into()));
            if self.qualities.len() > 1 {
                let sd = sqrt(Variance::evaluate(&self.qualities));
                info.push((GQ_STDEV_KEY, formatTwoDecimals(sd).into()));
            }
        }
        Ok(())
    }
}
