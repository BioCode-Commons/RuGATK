//! Persistent filter/model coordination for the four FilterMutectCalls passes.
//! Resources are owned by the traversal. Borrowing them avoids self-referential
//! structures and retains each filter's learned state across every pass.
use super::{applyFiltersAndAccumulateOutputStats, Mutect2FilteringEngine};
use crate::{
    error_probabilities::ErrorProbabilities,
    failure::HtsResult,
    filtering_output_stats_native::FilteringOutputStats,
    mutect2_filter::Mutect2Filter,
    somatic_clustering_model::SomaticClusteringModel,
    somatic_datum::Datum,
    threshold_calculator_native::ThresholdCalculator,
};
use ruhtsjdk::htsjdk::variant::variantcontext::VariantContext;
use std::{cell::RefCell, path::Path};

/// Read-only model access for both existing standalone filter callers and a
/// traversal whose learning steps update the same model between evaluations.
pub enum ModelSource<'a> {
    Borrowed(&'a SomaticClusteringModel),
    Learning(&'a RefCell<SomaticClusteringModel>),
}
impl ModelSource<'_> {
    fn with<T>(&self, read: impl FnOnce(&SomaticClusteringModel) -> T) -> T {
        match self {
            Self::Borrowed(model) => read(model),
            Self::Learning(model) => read(&model.borrow()),
        }
    }
    pub(crate) fn probabilityOfSequencingError(&self, datum: &Datum) -> HtsResult<f64> {
        self.with(|model| model.probabilityOfSequencingError(datum))
    }
    pub(crate) fn logLikelihoodGivenSomatic(&self, total: i32, alt: i32) -> HtsResult<f64> {
        self.with(|model| model.logLikelihoodGivenSomatic(total, alt))
    }
    pub(crate) fn getLogPriorOfVariantVersusArtifact(&self) -> f64 {
        self.with(SomaticClusteringModel::getLogPriorOfVariantVersusArtifact)
    }
    pub(crate) fn getLogPriorOfSomaticVariant(&self, vc: &VariantContext, alt: usize) -> HtsResult<f64> {
        self.with(|model| model.getLogPriorOfSomaticVariant(vc, alt))
    }
}

pub struct FilteringPasses<'a> {
    engine: &'a Mutect2FilteringEngine,
    model: &'a RefCell<SomaticClusteringModel>,
    filters: &'a [Box<dyn Mutect2Filter + 'a>],
    threshold: ThresholdCalculator,
    statistics: FilteringOutputStats<'a>,
}
impl<'a> FilteringPasses<'a> {
    pub fn new(
        engine: &'a Mutect2FilteringEngine,
        model: &'a RefCell<SomaticClusteringModel>,
        filters: &'a [Box<dyn Mutect2Filter + 'a>],
        threshold: ThresholdCalculator,
    ) -> Self {
        Self { engine, model, filters, threshold, statistics: FilteringOutputStats::new(filters) }
    }

    pub fn getThreshold(&self) -> f64 { self.threshold.getThreshold() }

    pub fn accumulateData(&mut self, vc: &VariantContext) -> HtsResult<()> {
        // GVCF NON_REF-only sites do not contribute to any learning state.
        if !vc.getAlleles().iter().any(|allele| allele.isNonReference() && !allele.isNonRefAllele()) {
            return Ok(());
        }
        let errors = ErrorProbabilities::new(self.filters, vc)?;
        for filter in self.filters {
            filter.accumulateDataForLearning(vc, &errors)?;
        }
        let mut depths = self.engine.sumADsOverSamples(vc, true, false)?;
        let lods = Mutect2FilteringEngine::getTumorLogOdds(vc)?;
        self.model.borrow_mut().recordOptional(
            &mut depths, lods.as_deref(), errors.getTechnicalArtifactProbabilities(),
            errors.getNonSomaticProbabilities(), vc,
        )?;
        self.threshold.addCombinedErrorProbabilites(errors.getCombinedErrorProbabilities());
        Ok(())
    }

    pub fn learnParameters(&mut self) -> HtsResult<()> {
        for filter in self.filters {
            filter.learnParametersAndClearAccumulatedData()?;
        }
        self.model.borrow_mut().learnAndClearAccumulatedData()?;
        self.threshold.relearnThresholdAndClearAcumulatedProbabilities()?;
        self.statistics.clear();
        Ok(())
    }

    pub fn learnThreshold(&mut self) -> HtsResult<()> {
        self.threshold.relearnThresholdAndClearAcumulatedProbabilities()?;
        self.statistics.clear();
        Ok(())
    }

    pub fn applyFiltersAndAccumulateOutputStats(&mut self, vc: &VariantContext) -> HtsResult<VariantContext> {
        let errors = ErrorProbabilities::new(self.filters, vc)?;
        applyFiltersAndAccumulateOutputStats(vc, &errors, &mut self.statistics, self.threshold.getThreshold())
    }

    pub fn writeFilteringStats(&self, output: &Path) -> HtsResult<()> {
        self.statistics.writeFilteringStats(output, self.threshold.getThreshold(),
            &self.model.borrow().clusteringMetadata())
    }
}
