//! Per-allele probability of a sequencing error under the supplied model.
#![allow(non_snake_case)]
use crate::{
    failure::HtsResult,
    gatk_vcf_constants as keys,
    mutect2_allele_filter_native::{self, Mutect2AlleleFilter},
    mutect2_filter::Mutect2Filter,
    mutect2_filtering_engine_native::Mutect2FilteringEngine,
    mutect_error_type::ErrorType,
    queryname_sam::exception,
    somatic_clustering_model::SomaticClusteringModel,
    somatic_datum::Datum,
};
use ruhtsjdk::htsjdk::variant::variantcontext::VariantContext;
pub struct TumorEvidenceFilter<'a> {
    engine: &'a Mutect2FilteringEngine,
    model: crate::mutect2_filtering_engine_native::ModelSource<'a>,
}
impl<'a> TumorEvidenceFilter<'a> {
    pub fn new(engine: &'a Mutect2FilteringEngine, model: &'a SomaticClusteringModel) -> Self {
        Self { engine, model: crate::mutect2_filtering_engine_native::ModelSource::Borrowed(model) }
    }
}
impl<'a> TumorEvidenceFilter<'a> {
    pub fn withLearningModel(engine: &'a Mutect2FilteringEngine, model: &'a std::cell::RefCell<SomaticClusteringModel>) -> Self {
        Self { engine, model: crate::mutect2_filtering_engine_native::ModelSource::Learning(model) }
    }
}
impl Mutect2Filter for TumorEvidenceFilter<'_> {
    fn isVariantFilter(&self) -> bool {
        false
    }
    fn errorType(&self) -> ErrorType {
        ErrorType::SEQUENCING
    }
    fn filterName(&self) -> &'static str {
        keys::TUMOR_EVIDENCE_FILTER_NAME
    }
    fn phredScaledPosteriorAnnotationName(&self) -> Option<&'static str> {
        Some(keys::SEQUENCING_QUAL_KEY)
    }
    fn requiredInfoAnnotations(&self) -> &'static [&'static str] {
        &[keys::TUMOR_LOG_10_ODDS_KEY]
    }
    fn errorProbabilities(&self, vc: &VariantContext) -> HtsResult<Vec<f64>> {
        mutect2_allele_filter_native::errorProbabilities(self, vc)
    }
}
impl Mutect2AlleleFilter for TumorEvidenceFilter<'_> {
    fn calculateErrorProbabilityForAlleles(&self, vc: &VariantContext) -> HtsResult<Vec<f64>> {
        let lods = Mutect2FilteringEngine::getTumorLogOdds(vc)?;
        let depths = self.engine.sumADsOverSamples(vc, true, false)?;
        let total = depths.iter().copied().map(i64::from).sum::<i64>() as i32;
        let lods = lods.ok_or_else(|| {
            exception(
                "java.lang.NullPointerException",
                "Cannot read the array length because \"tumorLods\" is null",
            )
        })?;
        lods.into_iter()
            .enumerate()
            .map(|(i, lod)| {
                let alt = *depths.get(i + 1).ok_or_else(|| {
                    exception(
                        "java.lang.ArrayIndexOutOfBoundsException",
                        format!("Index {} out of bounds for length {}", i + 1, depths.len()),
                    )
                })?;
                self.model.probabilityOfSequencingError(&Datum::new(
                    lod,
                    0.,
                    0.,
                    alt,
                    total,
                    SomaticClusteringModel::indelLength(vc, i)?,
                ))
            })
            .collect()
    }
}
