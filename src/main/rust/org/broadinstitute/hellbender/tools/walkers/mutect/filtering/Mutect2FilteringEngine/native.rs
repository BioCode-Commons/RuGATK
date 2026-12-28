//! Shared sample selection, four-pass model learning, and final somatic filtering.
#![allow(non_snake_case)]
/// Math.max(Math.min(probability,1.0),0.0) must turn negative zero positive.
pub fn roundFinitePrecisionErrors(probability: f64) -> f64 {
    if probability <= 0. {
        0.
    } else if probability > 1. {
        1.
    } else {
        probability
    }
}

use crate::{
    annotation_utils_native::encodeAnyASListWithRawDelim,
    error_probabilities::ErrorProbabilities,
    failure::{Failure, HtsResult},
    filtering_output_stats_native::FilteringOutputStats,
    gatk_vcf_constants as keys,
    m2_filters_argument_collection::M2FiltersArgumentCollection,
    mutect2_filter::Mutect2Filter,
    quality_utils::errorProbToQual,
    queryname_sam::exception,
    reference_context_native::ReferenceContext,
    somatic_clustering_model::SomaticClusteringModel,
    threshold_calculator_native::ThresholdCalculator,
    variant_walker_base_native::internal,
};
use ruhtsjdk::htsjdk::variant::{
    variantcontext::{Genotype, VariantContext, VariantContextBuilder},
    vcf::VCFHeader,
};
use std::{collections::HashSet, path::Path};

/// Header-dependent part of the engine used by filters that do not learn a model.
#[derive(Debug)]
pub struct Mutect2FilteringEngine {
    normalSamples: HashSet<String>,
}
impl Mutect2FilteringEngine {
    pub fn fromHeader(header: &VCFHeader) -> Self {
        let normalSamples = header
            .getMetaDataInInputOrder()
            .iter()
            .filter(|line| line.getKey() == "normal_sample")
            .filter_map(|line| line.getValue().map(str::to_owned))
            .collect();
        Self { normalSamples }
    }
    pub fn isNormal(&self, genotype: &Genotype) -> bool {
        genotype
            .getSampleName()
            .is_some_and(|n| self.normalSamples.contains(n))
    }
    pub fn isTumor(&self, genotype: &Genotype) -> bool {
        !self.isNormal(genotype)
    }
    pub fn sumADsOverSamples(
        &self,
        vc: &VariantContext,
        includeTumor: bool,
        includeNormal: bool,
    ) -> HtsResult<Vec<i32>> {
        let n = vc.getAlleles().len();
        let mut depths = vec![0i32; n];
        for g in vc.getGenotypes().iterator().map_err(internal)? {
            if !(if self.isNormal(g) {
                includeNormal
            } else {
                includeTumor
            }) {
                continue;
            }
            let ad = g.getAD().ok_or_else(|| {
                exception(
                    "java.lang.NullPointerException",
                    "Cannot load from int array because \"ad\" is null",
                )
            })?;
            if ad.len() < n {
                return Err(exception(
                    "java.lang.ArrayIndexOutOfBoundsException",
                    format!("Index {} out of bounds for length {}", ad.len(), ad.len()),
                ));
            }
            for (d, &v) in depths.iter_mut().zip(ad) {
                *d = d.wrapping_add(v);
            }
        }
        Ok(depths)
    }
    pub fn getTumorLogOdds(vc: &VariantContext) -> HtsResult<Option<Vec<f64>>> {
        let key = keys::TUMOR_LOG_10_ODDS_KEY;
        let mut values = crate::variant_context_getters_native::attributeValueToDoubleArray(
            vc.getAttribute(key),
            key,
            -1.,
        )?;
        if let Some(values) = values.as_mut() {
            // MathUtils.LOG_10 = Math.log(10); the JDK constant is
            // 0x40026bb1bbb55516, identical to f64::consts::LN_10.
            for x in values {
                *x *= std::f64::consts::LN_10;
            }
        }
        Ok(values)
    }
}

pub const EPSILON: f64 = 1.0e-10;
pub fn posteriorProbabilityOfError(
    logOddsOfRealVersusError: f64,
    logPriorOfReal: f64,
) -> HtsResult<f64> {
    use crate::natural_log_utils_native::{log1mexp, normalizeFromLogToLinearSpace};
    let mut posterior = [
        logOddsOfRealVersusError + logPriorOfReal,
        log1mexp(logPriorOfReal, rupicard_jdk::java::lang::math::exp_f64),
    ];
    normalizeFromLogToLinearSpace(&mut posterior, crate::somatic_clustering_model::ln)?;
    Ok(posterior[1])
}

impl Mutect2FilteringEngine {
    pub fn weightedAverageOfTumorAFs(&self, vc: &VariantContext) -> HtsResult<Vec<f64>> {
        let mut totalWeight = 0.;
        let mut afs = vec![0.; vc.getAlternateAlleles().len()];
        for g in vc.getGenotypes().iterator().map_err(internal)? {
            if !self.isTumor(g) {
                continue;
            }
            let ad = g.getAD().ok_or_else(|| {
                exception(
                    "java.lang.IllegalArgumentException",
                    "the input array cannot be null",
                )
            })?;
            let weight = ad.iter().copied().map(i64::from).sum::<i64>() as f64;
            totalWeight += weight;
            let sample = crate::variant_context_getters_native::getAttributeAsDoubleArray(
                g,
                keys::ALLELE_FRACTION_KEY,
                0.,
            )?
            .unwrap_or_else(|| vec![0.]);
            if sample.len() != afs.len() {
                return Err(exception(
                    "java.lang.IllegalArgumentException",
                    "Arrays must have same length",
                ));
            }
            for (a, v) in afs.iter_mut().zip(sample) {
                *a += v * weight;
            }
        }
        let scale = 1. / totalWeight;
        for x in &mut afs {
            *x *= scale;
        }
        Ok(afs)
    }
}

pub const MIN_REPORTABLE_ERROR_PROBABILITY: f64 = 0.1;
pub const STANDARD_MUTECT_INFO_FIELDS_FOR_FILTERING: &[&str] = &[
    keys::MEDIAN_MAPPING_QUALITY_KEY,
    keys::MEDIAN_BASE_QUALITY_KEY,
    keys::MEDIAN_READ_POSITON_KEY,
    keys::MEDIAN_FRAGMENT_LENGTH_KEY,
];

type Filters<'a> = Vec<Box<dyn Mutect2Filter + 'a>>;

#[cfg(feature = "gkl-bgzf")]
fn readOrientationFilter<'a>(
    engine: &'a Mutect2FilteringEngine,
    reference: &'a mut ReferenceContext,
    archives: &[std::path::PathBuf],
) -> HtsResult<crate::read_orientation_filter::ReadOrientationFilter<'a>> {
    use crate::{
        io_utils::extractTarGz,
        read_orientation_filter::ReadOrientationFilter,
        train_variant_annotations_model::TemporaryFiles,
        variant_walker::native::user,
    };
    use std::fs;

    // IOUtils.createTempDir uses Files.createTempDirectory, whose default
    // directory on the JDK is independent of a command's --tmp-dir.
    struct ExtractDir(TemporaryFiles);
    impl Drop for ExtractDir {
        fn drop(&mut self) {
            // TemporaryFiles removes its own directory. First remove the
            // archive members, including any left by a partial extraction.
            if let Ok(entries) = fs::read_dir(self.0.directory()) {
                for entry in entries.flatten() {
                    if entry.file_type().is_ok_and(|t| t.is_dir()) {
                        let _ = fs::remove_dir_all(entry.path());
                    } else {
                        let _ = fs::remove_file(entry.path());
                    }
                }
            }
        }
    }

    let mut dirs = Vec::with_capacity(archives.len());
    let mut tables = Vec::new();
    for archive in archives {
        let owner = ExtractDir(TemporaryFiles::createTempDirectory(None, |id| {
            format!("extract{}-{id}", std::process::id())
        }).map_err(|e| user(format!(
            "Failure working with the tmp directory {}. Try changing the tmp dir with with --tmp-dir on the command line.  Exact error was {}",
            if cfg!(target_os = "linux") { "/tmp".to_owned() } else { std::env::temp_dir().display().to_string() },
            e.1,
        )))?);
        let directory = owner.0.directory();
        extractTarGz(archive, directory, false)?;
        // File.listFiles is not sorted. Last table for the same sample wins.
        for file in fs::read_dir(directory).map_err(internal)? {
            tables.push(file.map_err(internal)?.path());
        }
        dirs.push(owner);
    }
    // The constructor reads every table into owned prior collections.
    ReadOrientationFilter::new(engine, reference, &tables)
}

impl Mutect2FilteringEngine {
    pub(crate) fn buildFiltersList<'a>(
        &'a self,
        args: &mut M2FiltersArgumentCollection,
        model: &'a SomaticClusteringModel,
        reference: &'a mut ReferenceContext,
    ) -> HtsResult<Filters<'a>> {
        use crate::{
            base_quality_filter::native::BaseQualityFilter,
            clustered_events_filter::native::ClusteredEventsFilter,
            contamination_filter_native::ContaminationFilter,
            duplicated_alt_read_filter::DuplicatedAltReadFilter,
            filtered_haplotype_filter::FilteredHaplotypeFilter,
            fragment_length_filter::native::FragmentLengthFilter,
            germline_filter::GermlineFilter,
            mapping_quality_filter::MappingQualityFilter,
            min_allele_fraction_filter::native::MinAlleleFractionFilter,
            multiallelic_filter::native::MultiallelicFilter,
            n_ratio_filter::native::NRatioFilter,
            normal_artifact_filter::NormalArtifactFilter,
            panel_of_normals_filter::PanelOfNormalsFilter,
            polymerase_slippage_filter::PolymeraseSlippageFilter,
            read_position_filter::native::ReadPositionFilter,
            strand_artifact_filter::StrandArtifactFilter,
            strict_strand_bias_filter::StrictStrandBiasFilter,
            tumor_evidence_filter::TumorEvidenceFilter,
        };
        if args.mitochondria || args.microbial {
            return Err(Failure(69, "Only human somatic whole-genome filtering is supported".into()));
        }

        let mut filters: Filters<'a> = Vec::with_capacity(19);
        filters.push(Box::new(TumorEvidenceFilter::new(self, model)));
        filters.push(Box::new(BaseQualityFilter::new(args.minMedianBaseQuality.into())));
        filters.push(Box::new(MappingQualityFilter::new(
            args.getMinMedianMappingQuality().into(), args.longIndelLength,
        )));
        filters.push(Box::new(DuplicatedAltReadFilter::new(args.uniqueAltReadCount)));
        filters.push(Box::new(StrandArtifactFilter::new()));
        filters.push(Box::new(ContaminationFilter::new(
            &args.contaminationTables, args.contaminationEstimate, self, model,
        )?));
        filters.push(Box::new(StrictStrandBiasFilter::new(args.minReadsOnEachStrand)));
        filters.push(Box::new(ReadPositionFilter::new(args.minMedianReadPosition.into())));
        filters.push(Box::new(MinAlleleFractionFilter::new(args.minAf, self)));
        filters.push(Box::new(NormalArtifactFilter::new(
            args.normalPileupPValueThreshold, self, model,
        )));
        filters.push(Box::new(NRatioFilter::new(args.nRatio, self)));
        filters.push(Box::new(PanelOfNormalsFilter));
        if !args.readOrientationPriorTarGzs.is_empty() {
            #[cfg(feature = "gkl-bgzf")]
            filters.push(Box::new(readOrientationFilter(
                self, reference, &args.readOrientationPriorTarGzs,
            )?));
            #[cfg(not(feature = "gkl-bgzf"))]
            {
                let _ = reference;
                return Err(Failure(69, "Read-orientation archives require TAR extraction support".into()));
            }
        }
        filters.push(Box::new(ClusteredEventsFilter::new(
            args.maxEventsInRegion, args.maxEventsInHaplotype,
        )));
        filters.push(Box::new(MultiallelicFilter::new(args.numAltAllelesThreshold)));
        filters.push(Box::new(FragmentLengthFilter::new(
            args.maxMedianFragmentLengthDifference.into(),
        )));
        filters.push(Box::new(PolymeraseSlippageFilter::new(
            args.minSlippageLength, args.slippageRate, self, model,
        )));
        filters.push(Box::new(FilteredHaplotypeFilter::new(
            args.maxDistanceToFilteredCallOnSameHaplotype.into(), self,
        )));
        filters.push(Box::new(GermlineFilter::new(
            &args.tumorSegmentationTables, self, model,
        )?));
        Ok(filters)
    }
}

/// Keep the filter list in the caller's frame, so each filter, its
/// per-variant probabilities and its output counts have one stable identity.
pub(crate) struct FilteringPasses<'a> {
    engine: &'a Mutect2FilteringEngine,
    filters: &'a [Box<dyn Mutect2Filter + 'a>],
    somaticClusteringModel: &'a SomaticClusteringModel,
    thresholdCalculator: ThresholdCalculator,
    filteringOutputStats: FilteringOutputStats<'a>,
}

impl<'a> FilteringPasses<'a> {
    pub(crate) fn new(
        engine: &'a Mutect2FilteringEngine,
        filters: &'a [Box<dyn Mutect2Filter + 'a>],
        somaticClusteringModel: &'a SomaticClusteringModel,
        thresholdCalculator: ThresholdCalculator,
    ) -> Self {
        Self {
            engine,
            filters,
            somaticClusteringModel,
            thresholdCalculator,
            filteringOutputStats: FilteringOutputStats::new(filters),
        }
    }

    fn getThreshold(&self) -> f64 {
        self.thresholdCalculator.getThreshold()
    }

    pub(crate) fn accumulateData(&mut self, vc: &VariantContext) -> HtsResult<()> {
        if !vc.getAlleles().iter().any(|a| a.isNonReference() && !a.isNonRefAllele()) {
            return Ok(());
        }
        let errors = ErrorProbabilities::new(self.filters, vc)?;
        for filter in self.filters {
            filter.accumulateDataForLearning(vc, &errors)?;
        }
        let mut tumorADs = self.engine.sumADsOverSamples(vc, true, false)?;
        let tumorLogOdds = Mutect2FilteringEngine::getTumorLogOdds(vc)?;
        self.somaticClusteringModel.recordNullable(
            &mut tumorADs,
            tumorLogOdds.as_deref(),
            errors.getTechnicalArtifactProbabilities(),
            errors.getNonSomaticProbabilities(),
            vc,
        )?;
        self.thresholdCalculator.addCombinedErrorProbabilites(errors.getCombinedErrorProbabilities());
        Ok(())
    }

    pub(crate) fn learnParameters(&mut self) -> HtsResult<()> {
        for filter in self.filters {
            filter.learnParametersAndClearAccumulatedData()?;
        }
        self.somaticClusteringModel.learnAndClearAccumulatedData()?;
        self.learnThreshold()
    }

    pub(crate) fn learnThreshold(&mut self) -> HtsResult<()> {
        self.thresholdCalculator.relearnThresholdAndClearAcumulatedProbabilities()?;
        self.filteringOutputStats.clear();
        Ok(())
    }

    pub(crate) fn writeFilteringStats(&self, path: &Path) -> HtsResult<()> {
        self.filteringOutputStats.writeFilteringStats(
            path, self.getThreshold(), &self.somaticClusteringModel.clusteringMetadata(),
        )
    }

    pub(crate) fn applyFiltersAndAccumulateOutputStats(
        &mut self,
        vc: VariantContext,
    ) -> HtsResult<VariantContext> {
        use keys::{AS_FILTER_STATUS_KEY, FAIL, SITE_LEVEL_FILTERS};
        use rupicard_jdk::java::lang::math::{max_f64, min_f64};

        let errors = ErrorProbabilities::new(self.filters, &vc)?;
        let threshold = self.getThreshold();
        // The first epsilon is applied by the engine, the second inside
        // FilteringOutputStats when a filter-specific count is recorded.
        self.filteringOutputStats.recordCall(&errors, threshold - EPSILON)?;
        let errorThreshold = min_f64(1. - EPSILON, max_f64(EPSILON, threshold));
        let mut siteFilters = Vec::new();

        // ErrorProbabilities has already validated the common width. Build
        // the transposed columns directly, in the original filter order.
        let mut byAllele: Vec<Vec<&'static str>> = Vec::new();
        for (filter, values) in errors.getProbabilitiesForAlleleFilters() {
            if values.is_empty() {
                continue;
            }
            if byAllele.is_empty() {
                byAllele.resize_with(values.len(), Vec::new);
            }
            let name = filter.filterName();
            if addFilterStrings(&mut byAllele, values, errorThreshold, name) {
                putSiteFilter(&mut siteFilters, name, 1.);
            }
        }

        let alts = vc.getAlternateAlleles();
        let mut columns = byAllele.iter();
        let mut ordered = Vec::with_capacity(alts.len());
        for allele in alts {
            if allele.isSymbolic() {
                ordered.push(SITE_LEVEL_FILTERS.to_owned());
            } else {
                let names = columns.next().ok_or_else(|| {
                    exception("java.util.NoSuchElementException", "")
                })?;
                ordered.push(getDistinctFiltersForAllele(names));
            }
        }
        let asStatus = encodeAnyASListWithRawDelim(&ordered);

        let mut qualities = Vec::new();
        for (filter, probability) in errors.getProbabilitiesForVariantFilters() {
            if let Some(key) = filter.phredScaledPosteriorAnnotationName() {
                if filter.requiredInfoAnnotations().iter().all(|key| vc.hasAttribute(key)) {
                    qualities.push((key, i32::from(errorProbToQual(probability)?)));
                }
            }
            if probability > errorThreshold {
                putSiteFilter(&mut siteFilters, filter.filterName(), probability);
            }
        }

        // The original checks symbolic indexes against the already compacted
        // columns a second time here. Preserve that behavior for mixed sites.
        if siteFilters.is_empty() && !byAllele.is_empty() {
            let anyPassed = byAllele.iter().enumerate().any(|(i, names)| {
                !alts.get(i).is_some_and(|a| a.isSymbolic()) && names.is_empty()
            });
            if !anyPassed {
                siteFilters.push((FAIL, 1.));
            }
        }
        let maxErrorProb = siteFilters.iter().map(|&(_, p)| p).reduce(max_f64).unwrap_or(1.);
        let minReportable = min_f64(maxErrorProb, MIN_REPORTABLE_ERROR_PROBABILITY);
        let mut builder = VariantContextBuilder::fromOwnedVariant(vc);
        // An explicit empty set writes PASS, even if the input was unfiltered.
        builder.filters(siteFilters.into_iter().filter_map(|(key, p)| (p >= minReportable).then_some(key)));
        builder.attribute(AS_FILTER_STATUS_KEY, asStatus);
        for (key, quality) in qualities {
            builder.attribute(key, quality);
        }
        builder.makeOwned().map_err(internal)
    }
}

// A column with no failures is SITE. Dropping the SITE placeholders on
// insertion preserves the order of the remaining distinct filter names.
fn addFilterStrings(
    byAllele: &mut [Vec<&'static str>],
    probabilities: &[f64],
    errorThreshold: f64,
    filterName: &'static str,
) -> bool {
    let mut allFailed = true;
    for (names, &probability) in byAllele.iter_mut().zip(probabilities) {
        if probability > errorThreshold {
            if !names.contains(&filterName) {
                names.push(filterName);
            }
        } else {
            allFailed = false;
        }
    }
    allFailed
}

fn getDistinctFiltersForAllele(names: &[&str]) -> String {
    if names.is_empty() {
        keys::SITE_LEVEL_FILTERS.to_owned()
    } else {
        // AnnotationUtils.encodeStringList on borrowed filter names.
        names.join(",")
    }
}

fn putSiteFilter(
    filters: &mut Vec<(&'static str, f64)>,
    name: &'static str,
    probability: f64,
) {
    if let Some((_, p)) = filters.iter_mut().find(|(key, _)| *key == name) {
        *p = probability;
    } else {
        filters.push((name, probability));
    }
}
