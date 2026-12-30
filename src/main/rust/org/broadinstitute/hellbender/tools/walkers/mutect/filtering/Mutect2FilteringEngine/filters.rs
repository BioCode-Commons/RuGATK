//! Construct the original ordered filter list once for all learning passes.
use super::Mutect2FilteringEngine;
use crate::{failure::HtsResult, m2_filters_argument_collection::M2FiltersArgumentCollection,
    mutect2_filter::Mutect2Filter, reference_context_native::ReferenceContext,
    somatic_clustering_model::SomaticClusteringModel};
use std::{cell::RefCell, path::PathBuf};

/// Archive extraction is supplied by the traversal, which owns its temporary
/// directories. Invoke it at the original point in constructor order, after
/// contamination tables and before optional germline/segmentation filters.
pub fn buildFiltersList<'a>(
    options: &mut M2FiltersArgumentCollection,
    engine: &'a Mutect2FilteringEngine,
    model: &'a RefCell<SomaticClusteringModel>,
    reference: &'a mut ReferenceContext,
    extractOrientationTables: impl FnOnce(&[PathBuf]) -> HtsResult<Vec<PathBuf>>,
) -> HtsResult<Vec<Box<dyn Mutect2Filter + 'a>>> {
    let mut filters: Vec<Box<dyn Mutect2Filter + 'a>> = Vec::new();
    filters.push(Box::new(crate::tumor_evidence_filter::TumorEvidenceFilter::withLearningModel(engine, model)));
    filters.push(Box::new(crate::base_quality_filter::native::BaseQualityFilter::new(f64::from(options.minMedianBaseQuality))));
    filters.push(Box::new(crate::mapping_quality_filter::MappingQualityFilter::new(
        f64::from(options.getMinMedianMappingQuality()), options.longIndelLength)));
    filters.push(Box::new(crate::duplicated_alt_read_filter::DuplicatedAltReadFilter::new(options.uniqueAltReadCount)));
    filters.push(Box::new(crate::strand_artifact_filter::StrandArtifactFilter::new()));
    filters.push(Box::new(crate::contamination_filter_native::ContaminationFilter::withLearningModel(
        &options.contaminationTables, options.contaminationEstimate, engine, model)?));
    filters.push(Box::new(crate::strict_strand_bias_filter::StrictStrandBiasFilter::new(options.minReadsOnEachStrand)));
    filters.push(Box::new(crate::read_position_filter::native::ReadPositionFilter::new(f64::from(options.minMedianReadPosition))));
    filters.push(Box::new(crate::min_allele_fraction_filter::native::MinAlleleFractionFilter::new(options.minAf, engine)));
    filters.push(Box::new(crate::normal_artifact_filter::NormalArtifactFilter::withLearningModel(
        options.normalPileupPValueThreshold, engine, model)));
    filters.push(Box::new(crate::n_ratio_filter::native::NRatioFilter::new(options.nRatio, engine)));
    filters.push(Box::new(crate::panel_of_normals_filter::PanelOfNormalsFilter));
    if !options.readOrientationPriorTarGzs.is_empty() {
        let tables = extractOrientationTables(&options.readOrientationPriorTarGzs)?;
        filters.push(Box::new(crate::read_orientation_filter::ReadOrientationFilter::new(engine, reference, &tables)?));
    }
    if !options.mitochondria && !options.microbial {
        filters.push(Box::new(crate::clustered_events_filter::native::ClusteredEventsFilter::new(
            options.maxEventsInRegion, options.maxEventsInHaplotype)));
        filters.push(Box::new(crate::multiallelic_filter::native::MultiallelicFilter::new(options.numAltAllelesThreshold)));
        filters.push(Box::new(crate::fragment_length_filter::native::FragmentLengthFilter::new(
            f64::from(options.maxMedianFragmentLengthDifference))));
        filters.push(Box::new(crate::polymerase_slippage_filter::PolymeraseSlippageFilter::withLearningModel(
            options.minSlippageLength, options.slippageRate, engine, model)));
        filters.push(Box::new(crate::filtered_haplotype_filter::FilteredHaplotypeFilter::new(
            f64::from(options.maxDistanceToFilteredCallOnSameHaplotype), engine)));
        filters.push(Box::new(crate::germline_filter::GermlineFilter::withLearningModel(
            &options.tumorSegmentationTables, engine, model)?));
    }
    if options.microbial {
        filters.push(Box::new(crate::polymerase_slippage_filter::PolymeraseSlippageFilter::withLearningModel(
            options.minSlippageLength, options.slippageRate, engine, model)));
    }
    Ok(filters)
}
