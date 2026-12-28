//! ModelSegments.java, per-sample modeling and joint kernel segmentation.
#![allow(non_snake_case)]
use crate::{
    allele_fraction_prior::AlleleFractionPrior,
    allelic_count_collection::AllelicCountCollection,
    copy_number_argument_validation_utils::{
        illegalArgument, integer, validateAndPrepareOutputDirectories, validateInputs,
    },
    copy_number_sample_metadata::SampleMetadata,
    copy_ratio::CopyRatio,
    copy_ratio_collection::CopyRatioCollection,
    copy_ratio_segment::CopyRatioSegment,
    copy_ratio_segment_collection::CopyRatioSegmentCollection,
    failure::{Failure, HtsResult},
    legacy_segment::LegacySegment,
    legacy_segment_collection::LegacySegmentCollection,
    locatable_metadata::LocatableMetadata,
    multidimensional_modeller::MultidimensionalModeller,
    multisample_multidimensional_kernel_segmenter::MultisampleMultidimensionalKernelSegmenter,
    naive_heterozygous_pileup_genotyping_utils::{
        genotypeHets, NaiveHeterozygousPileupGenotypingResult,
    },
    simple_interval::SimpleInterval,
    simple_interval_collection::SimpleIntervalCollection,
    simple_locatable_metadata::SimpleLocatableMetadata,
    somatic_genotyping_argument_collection::*,
    somatic_modeling_argument_collection::*,
    somatic_segmentation_argument_collection::*,
    variant_walker::native::{report, user},
};
use ruhtsjdk::htsjdk::samtools::util::{Interval, IntervalList};
use rupicard_barclay::argparser::command_line_argument_parser::{
    ArgumentSpec as Spec, CommandLineArgumentParser, ParsedArguments,
};
use rupicard_jdk::java::{
    lang::{
        double,
        j_str::JStr,
        object::{JavaEq, JavaHash},
    },
    util::hash_set::HashSet,
};
use std::{
    ffi::OsStr,
    path::{Path, PathBuf},
    process::ExitCode,
};

pub const HET_ALLELIC_COUNTS_FILE_SUFFIX: &str = ".hets.tsv";
pub const NORMAL_HET_ALLELIC_COUNTS_FILE_SUFFIX: &str = ".hets.normal.tsv";
pub const SEGMENTS_FILE_SUFFIX: &str = ".seg";
pub const PICARD_INTERVAL_LIST_FILE_SUFFIX: &str = ".interval_list";
pub const BEGIN_FIT_FILE_TAG: &str = ".modelBegin";
pub const FINAL_FIT_FILE_TAG: &str = ".modelFinal";
pub const COPY_RATIO_MODEL_PARAMETER_FILE_SUFFIX: &str = ".cr.param";
pub const ALLELE_FRACTION_MODEL_PARAMETER_FILE_SUFFIX: &str = ".af.param";
pub const COPY_RATIO_SEGMENTS_FOR_CALLER_FILE_SUFFIX: &str = ".cr.seg";
pub const COPY_RATIO_LEGACY_SEGMENTS_FILE_SUFFIX: &str = ".cr.igv.seg";
pub const ALLELE_FRACTION_LEGACY_SEGMENTS_FILE_SUFFIX: &str = ".af.igv.seg";

const FIELDS: &[Spec<'static>] = &[
    Spec::new("denoised-copy-ratios", "", false, true),
    Spec::new("allelic-counts", "", false, true),
    Spec::new("normal-allelic-counts", "", false, false),
    Spec::new("segments", "", false, false),
    Spec::new("output-prefix", "", false, false).required(),
    Spec::new("output", "O", false, false).required(),
    Spec::new(MINIMUM_TOTAL_ALLELE_COUNT_CASE_LONG_NAME, "", false, false),
    Spec::new(
        MINIMUM_TOTAL_ALLELE_COUNT_NORMAL_LONG_NAME,
        "",
        false,
        false,
    ),
    Spec::new(
        GENOTYPING_HOMOZYGOUS_LOG_RATIO_THRESHOLD_LONG_NAME,
        "",
        false,
        false,
    ),
    Spec::new(GENOTYPING_BASE_ERROR_RATE_LONG_NAME, "", false, false),
    Spec::new(
        MAXIMUM_NUMBER_OF_SEGMENTS_PER_CHROMOSOME_LONG_NAME,
        "",
        false,
        false,
    ),
    Spec::new(KERNEL_VARIANCE_COPY_RATIO_LONG_NAME, "", false, false),
    Spec::new(KERNEL_VARIANCE_ALLELE_FRACTION_LONG_NAME, "", false, false),
    Spec::new(KERNEL_SCALING_ALLELE_FRACTION_LONG_NAME, "", false, false),
    Spec::new(KERNEL_APPROXIMATION_DIMENSION_LONG_NAME, "", false, false),
    Spec::new(WINDOW_SIZE_LONG_NAME, "", false, true),
    Spec::new(
        NUMBER_OF_CHANGEPOINTS_PENALTY_FACTOR_LONG_NAME,
        "",
        false,
        false,
    ),
    Spec::new(
        MINOR_ALLELE_FRACTION_PRIOR_ALPHA_LONG_NAME,
        "",
        false,
        false,
    ),
    Spec::new(NUMBER_OF_SAMPLES_COPY_RATIO_LONG_NAME, "", false, false),
    Spec::new(
        NUMBER_OF_BURN_IN_SAMPLES_COPY_RATIO_LONG_NAME,
        "",
        false,
        false,
    ),
    Spec::new(
        NUMBER_OF_SAMPLES_ALLELE_FRACTION_LONG_NAME,
        "",
        false,
        false,
    ),
    Spec::new(
        NUMBER_OF_BURN_IN_SAMPLES_ALLELE_FRACTION_LONG_NAME,
        "",
        false,
        false,
    ),
    Spec::new(
        SMOOTHING_CREDIBLE_INTERVAL_THRESHOLD_COPY_RATIO_LONG_NAME,
        "",
        false,
        false,
    ),
    Spec::new(
        SMOOTHING_CREDIBLE_INTERVAL_THRESHOLD_ALLELE_FRACTION_LONG_NAME,
        "",
        false,
        false,
    ),
    Spec::new(
        MAXIMUM_NUMBER_OF_SMOOTHING_ITERATIONS_LONG_NAME,
        "",
        false,
        false,
    ),
    Spec::new(
        NUMBER_OF_SMOOTHING_ITERATIONS_PER_FIT_LONG_NAME,
        "",
        false,
        false,
    ),
    Spec::new("tmp-dir", "", false, false).taggable(),
    Spec::new("QUIET", "", true, false),
    Spec::new("verbosity", "", false, false),
];

struct ModelSegments {
    outputDir: PathBuf,
    outputPrefix: String,
    genotypingArguments: SomaticGenotypingArgumentCollection,
    segmentationArguments: SomaticSegmentationArgumentCollection,
    modelingArguments: SomaticModelingArgumentCollection,
}

pub(crate) fn count(args: &ParsedArguments, name: &str, default: i32, min: i32) -> HtsResult<i32> {
    let n = integer(args, name, default)?;
    if n < min {
        return Err(Failure(
            1,
            format!("Argument {name} has a bad value: {n}. minimum allowed value {min}"),
        ));
    }
    Ok(n)
}

pub(crate) fn real(args: &ParsedArguments, name: &str, default: f64, min: f64, max: f64) -> HtsResult<f64> {
    let Some(raw) = args.get(name) else {
        return Ok(default);
    };
    let v = double::parseDouble(&JStr::from(raw)).map_err(|_| Failure(1, format!(
        "Argument {name} has a bad value: {raw}. Failure constructing 'Double' from the string '{raw}'."
    )))?;
    if v < min || v > max {
        let bound = if max.is_infinite() {
            format!("minimum allowed value {}", double::toString(min))
        } else {
            format!(
                "allowed range [{}, {}].",
                double::toString(min),
                double::toString(max)
            )
        };
        return Err(Failure(
            1,
            format!(
                "Argument {name} has a bad value: {}. {bound}",
                double::toString(v)
            ),
        ));
    }
    Ok(v)
}

// Optional java.io.File scalars can be explicitly cleared by Barclay.
fn optionalFile<'a>(args: &'a ParsedArguments<'_>, name: &str) -> Option<&'a str> {
    args.get(name).filter(|&value| value != "null")
}

impl ModelSegments {
    fn parseArguments(args: &ParsedArguments) -> HtsResult<(
        SomaticGenotypingArgumentCollection,
        SomaticSegmentationArgumentCollection,
        SomaticModelingArgumentCollection,
    )> {
        let mut g = SomaticGenotypingArgumentCollection::default();
        g.minTotalAlleleCountCase = count(
            args,
            MINIMUM_TOTAL_ALLELE_COUNT_CASE_LONG_NAME,
            g.minTotalAlleleCountCase,
            0,
        )?;
        g.minTotalAlleleCountNormal = count(
            args,
            MINIMUM_TOTAL_ALLELE_COUNT_NORMAL_LONG_NAME,
            g.minTotalAlleleCountNormal,
            0,
        )?;
        g.genotypingHomozygousLogRatioThreshold = real(
            args,
            GENOTYPING_HOMOZYGOUS_LOG_RATIO_THRESHOLD_LONG_NAME,
            g.genotypingHomozygousLogRatioThreshold,
            f64::NEG_INFINITY,
            f64::INFINITY,
        )?;
        g.genotypingBaseErrorRate = real(
            args,
            GENOTYPING_BASE_ERROR_RATE_LONG_NAME,
            g.genotypingBaseErrorRate,
            0.,
            1.,
        )?;
        let mut s = SomaticSegmentationArgumentCollection::default();
        s.maxNumSegmentsPerChromosome = count(
            args,
            MAXIMUM_NUMBER_OF_SEGMENTS_PER_CHROMOSOME_LONG_NAME,
            s.maxNumSegmentsPerChromosome,
            1,
        )?;
        s.kernelVarianceCopyRatio = real(
            args,
            KERNEL_VARIANCE_COPY_RATIO_LONG_NAME,
            s.kernelVarianceCopyRatio,
            0.,
            f64::INFINITY,
        )?;
        s.kernelVarianceAlleleFraction = real(
            args,
            KERNEL_VARIANCE_ALLELE_FRACTION_LONG_NAME,
            s.kernelVarianceAlleleFraction,
            0.,
            f64::INFINITY,
        )?;
        s.kernelScalingAlleleFraction = real(
            args,
            KERNEL_SCALING_ALLELE_FRACTION_LONG_NAME,
            s.kernelScalingAlleleFraction,
            0.,
            f64::INFINITY,
        )?;
        s.kernelApproximationDimension = count(
            args,
            KERNEL_APPROXIMATION_DIMENSION_LONG_NAME,
            s.kernelApproximationDimension,
            1,
        )?;
        if args.has(WINDOW_SIZE_LONG_NAME) {
            s.windowSizes.clear();
            for raw in args.values(WINDOW_SIZE_LONG_NAME) {
                let size = rupicard_jdk::java::lang::integer::parseInt(&JStr::from(raw.as_str()))
                    .map_err(|_| Failure(1, format!("Argument {WINDOW_SIZE_LONG_NAME} has a bad value: {raw}. Failure constructing 'Integer' from the string '{raw}'.")))?;
                if size < 1 {
                    return Err(Failure(1, format!("Argument {WINDOW_SIZE_LONG_NAME} has a bad value: {size}. minimum allowed value 1")));
                }
                if !s.windowSizes.contains(&size) {
                    s.windowSizes.push(size);
                }
            }
        }
        s.numChangepointsPenaltyFactor = real(
            args,
            NUMBER_OF_CHANGEPOINTS_PENALTY_FACTOR_LONG_NAME,
            s.numChangepointsPenaltyFactor,
            0.,
            f64::INFINITY,
        )?;
        let mut m = SomaticModelingArgumentCollection::default();
        m.minorAlleleFractionPriorAlpha = real(
            args,
            MINOR_ALLELE_FRACTION_PRIOR_ALPHA_LONG_NAME,
            m.minorAlleleFractionPriorAlpha,
            1.,
            f64::INFINITY,
        )?;
        m.numSamplesCopyRatio = count(
            args,
            NUMBER_OF_SAMPLES_COPY_RATIO_LONG_NAME,
            m.numSamplesCopyRatio,
            1,
        )?;
        m.numBurnInCopyRatio = count(
            args,
            NUMBER_OF_BURN_IN_SAMPLES_COPY_RATIO_LONG_NAME,
            m.numBurnInCopyRatio,
            0,
        )?;
        m.numSamplesAlleleFraction = count(
            args,
            NUMBER_OF_SAMPLES_ALLELE_FRACTION_LONG_NAME,
            m.numSamplesAlleleFraction,
            1,
        )?;
        m.numBurnInAlleleFraction = count(
            args,
            NUMBER_OF_BURN_IN_SAMPLES_ALLELE_FRACTION_LONG_NAME,
            m.numBurnInAlleleFraction,
            0,
        )?;
        m.smoothingCredibleIntervalThresholdCopyRatio = real(
            args,
            SMOOTHING_CREDIBLE_INTERVAL_THRESHOLD_COPY_RATIO_LONG_NAME,
            m.smoothingCredibleIntervalThresholdCopyRatio,
            0.,
            f64::INFINITY,
        )?;
        m.smoothingCredibleIntervalThresholdAlleleFraction = real(
            args,
            SMOOTHING_CREDIBLE_INTERVAL_THRESHOLD_ALLELE_FRACTION_LONG_NAME,
            m.smoothingCredibleIntervalThresholdAlleleFraction,
            0.,
            f64::INFINITY,
        )?;
        m.maxNumSmoothingIterations = count(
            args,
            MAXIMUM_NUMBER_OF_SMOOTHING_ITERATIONS_LONG_NAME,
            m.maxNumSmoothingIterations,
            0,
        )?;
        m.numSmoothingIterationsPerFit = count(
            args,
            NUMBER_OF_SMOOTHING_ITERATIONS_PER_FIT_LONG_NAME,
            m.numSmoothingIterationsPerFit,
            0,
        )?;
        Ok((g, s, m))
    }

    fn setModesAndValidateArguments(
        args: &ParsedArguments,
        g: SomaticGenotypingArgumentCollection,
        s: SomaticSegmentationArgumentCollection,
        m: SomaticModelingArgumentCollection,
    ) -> HtsResult<Self> {
        let copies = args.values("denoised-copy-ratios");
        let cases = args.values("allelic-counts");
        let normal = optionalFile(args, "normal-allelic-counts");
        let segments = optionalFile(args, "segments");
        let output = args.get("output").ok_or("Output directory is required.")?;
        let prefix = args
            .get("output-prefix")
            .ok_or("Output prefix is required.")?;
        let inputs = copies
            .iter()
            .chain(cases)
            .map(String::as_str)
            .chain(normal)
            .chain(segments);
        if inputs.clone().chain([output]).any(|p| p.contains("://")) {
            return Err(Failure(
                69,
                "ModelSegments requires local inputs and outputs in this build.".into(),
            ));
        }
        // The File overload checks existing inputs now. Missing inputs
        // are reported later, when the respective collection is read.
        validateInputs(inputs)?;
        if prefix == "null" {
            return Err(illegalArgument(
                "The string is null: string must not be null or empty.",
            ));
        }
        if prefix.is_empty() {
            return Err(illegalArgument(
                "The string is empty: string must not be null or empty.",
            ));
        }
        if output == "null" {
            return Err(illegalArgument("Null object is not allowed here."));
        }
        let outputDir = std::env::current_dir().map_err(user)?.join(output);
        validateAndPrepareOutputDirectories(&[&outputDir])?;
        if copies.is_empty() && cases.is_empty() {
            return Err(illegalArgument(
                "Must provide at least one denoised-copy-ratios file or allelic-counts file.",
            ));
        }
        if cases.is_empty() && normal.is_some() {
            return Err(illegalArgument("Must provide an allelic-counts file for the case sample to run in matched-normal mode."));
        }
        if normal.is_some() && g.minTotalAlleleCountCase > 0 {
            return Err(illegalArgument(concat!(
                "The minimum total count for filtering allelic counts in case samples must be set to zero in matched-normal mode. ",
                "If the effect of statistical noise due to low depth in case samples on segmentation is a concern, ",
                "consider using only denoised copy ratios or externally preprocessing allelic-count files ",
                "to remove sites that are poorly covered across all samples."
            )));
        }
        if copies.len() > 1 || cases.len() > 1 {
            if !copies.is_empty() && !cases.is_empty() && copies.len() != cases.len() {
                return Err(illegalArgument("Number of denoised-copy-ratios and allelic-counts files for the case samples must be equal if both input types are specified in multisample mode."));
            }
            if segments.is_some() {
                return Err(illegalArgument(
                    "Segments file cannot be specified in multisample mode.",
                ));
            }
        }
        m.validateArguments()?;
        Ok(Self {
            outputDir,
            outputPrefix: prefix.to_owned(),
            genotypingArguments: g,
            segmentationArguments: s,
            modelingArguments: m,
        })
    }

    fn file(&self, suffix: &str) -> PathBuf {
        self.outputDir.join(format!(
            "{}{suffix}",
            self.outputPrefix.trim_start_matches('/')
        ))
    }

    fn writeModeledSegmentsAndParameterFiles(
        &self,
        modeller: &mut MultidimensionalModeller,
        tag: &str,
    ) -> HtsResult<()> {
        modeller
            .getModeledSegments()?
            .write(&self.file(&format!("{tag}{SEGMENTS_FILE_SUFFIX}")))?;
        modeller.writeModelParameterFiles(
            &self.file(&format!("{tag}{COPY_RATIO_MODEL_PARAMETER_FILE_SUFFIX}")),
            &self.file(&format!(
                "{tag}{ALLELE_FRACTION_MODEL_PARAMETER_FILE_SUFFIX}"
            )),
        )
    }

    fn doWork(&self, args: &ParsedArguments) -> HtsResult<()> {
        let data = ModelSegmentsData::new(args, &self.genotypingArguments)?;
        let findSegmentation = || {
            let s = &self.segmentationArguments;
            MultisampleMultidimensionalKernelSegmenter::new(
                &data.denoisedCopyRatiosPerSample,
                data.genotypingResult.getHetAllelicCountsPerSample(),
            )?
            .findSegmentation(
                s.maxNumSegmentsPerChromosome,
                s.kernelVarianceCopyRatio,
                s.kernelVarianceAlleleFraction,
                s.kernelScalingAlleleFraction,
                s.kernelApproximationDimension,
                &s.windowSizes,
                s.numChangepointsPenaltyFactor,
                s.numChangepointsPenaltyFactor,
            )
        };
        if data.denoisedCopyRatiosPerSample.len() > 1 {
            let segments = findSegmentation()?;
            let mut list = IntervalList::withDictionary(
                segments.getMetadata().getSequenceDictionary().clone(),
            );
            for row in segments.getIntervals() {
                list.add(Interval::new(row.getContig(), row.getStart(), row.getEnd()))
                    .map_err(user)?;
            }
            return list
                .write(self.file(PICARD_INTERVAL_LIST_FILE_SUFFIX))
                .map_err(user);
        }
        let cr = &data.denoisedCopyRatiosPerSample[0];
        let metadata = cr.getMetadata();
        let het = &data.genotypingResult.getHetAllelicCountsPerSample()[0];
        if args.get("allelic-counts").is_some() {
            if let Some(normal) = data.genotypingResult.getHetNormalAllelicCounts() {
                normal.write(&self.file(NORMAL_HET_ALLELIC_COUNTS_FILE_SUFFIX))?;
            }
            het.write(&self.file(HET_ALLELIC_COUNTS_FILE_SUFFIX))?;
        }
        let segments = if let Some(segments) = data.segments {
            if segments.size() == 0 {
                return Err(illegalArgument(
                    "Segments file must contain at least one segment.",
                ));
            }
            SimpleIntervalCollection::new(metadata, segments.getRecords().to_vec())?
        } else {
            findSegmentation()?
        };
        let m = &self.modelingArguments;
        let mut modeller = MultidimensionalModeller::new(
            &segments,
            cr,
            het,
            AlleleFractionPrior::new(m.minorAlleleFractionPriorAlpha)?,
            m.numSamplesCopyRatio,
            m.numBurnInCopyRatio,
            m.numSamplesAlleleFraction,
            m.numBurnInAlleleFraction,
        )?;
        self.writeModeledSegmentsAndParameterFiles(&mut modeller, BEGIN_FIT_FILE_TAG)?;
        modeller.smoothSegments(
            m.maxNumSmoothingIterations,
            m.numSmoothingIterationsPerFit,
            m.smoothingCredibleIntervalThresholdCopyRatio,
            m.smoothingCredibleIntervalThresholdAlleleFraction,
        )?;
        self.writeModeledSegmentsAndParameterFiles(&mut modeller, FINAL_FIT_FILE_TAG)?;

        let modeled = modeller.getModeledSegments()?;
        let detector = cr.getMidpointOverlapDetector()?;
        let mut caller = Vec::with_capacity(modeled.getRecords().len());
        for s in modeled.getRecords() {
            let region = Interval::new(s.getContig(), s.getStart(), s.getEnd());
            // HTSJDK enumerates its interval tree in position order, inserting
            // each midpoint into a Java HashSet. Preserve that set's iteration
            // order for DoubleStream.average, including its low-order bits.
            let mut hits: Vec<_> = detector.getOverlaps(&region).into_iter().collect();
            hits.sort_unstable_by_key(CopyRatio::getStart);
            let mut set = HashSet::new();
            let unsupported = |_| {
                Failure(
                    69,
                    "Unsupported Java HashSet collision tree for segment mean.".into(),
                )
            };
            for hit in hits {
                set.add(hit).map_err(unsupported)?;
            }
            let ordered: Vec<_> = set.iter().map_err(unsupported)?.cloned().collect();
            caller.push(CopyRatioSegment::fromCopyRatios(
                s.getInterval().clone(),
                &ordered,
            )?);
        }
        CopyRatioSegmentCollection::new(metadata.clone(), caller)?
            .write(&self.file(COPY_RATIO_SEGMENTS_FOR_CALLER_FILE_SUFFIX))?;
        let mut ratios = Vec::with_capacity(modeled.getRecords().len());
        let mut fractions = Vec::with_capacity(modeled.getRecords().len());
        for s in modeled.getRecords() {
            ratios.push(LegacySegment::new(
                metadata.getSampleName(),
                s.getInterval().clone(),
                s.getNumPointsCopyRatio(),
                s.getLog2CopyRatioSimplePosteriorSummary().getDecile50(),
            )?);
            fractions.push(LegacySegment::new(
                metadata.getSampleName(),
                s.getInterval().clone(),
                s.getNumPointsAlleleFraction(),
                s.getMinorAlleleFractionSimplePosteriorSummary()
                    .getDecile50(),
            )?);
        }
        LegacySegmentCollection::new(metadata.clone(), ratios)?
            .write(&self.file(COPY_RATIO_LEGACY_SEGMENTS_FILE_SUFFIX))?;
        LegacySegmentCollection::new(metadata.clone(), fractions)?
            .write(&self.file(ALLELE_FRACTION_LEGACY_SEGMENTS_FILE_SUFFIX))
    }
}

pub(crate) struct ModelSegmentsData {
    denoisedCopyRatiosPerSample: Vec<CopyRatioCollection>,
    genotypingResult: NaiveHeterozygousPileupGenotypingResult,
    segments: Option<SimpleIntervalCollection>,
}

impl ModelSegmentsData {
    pub(crate) fn readFile<T>(file: &str, read: impl FnOnce(&Path) -> HtsResult<T>) -> HtsResult<T> {
        let path = Path::new(file);
        if matches!(path.try_exists(), Ok(false)) {
            let full = std::env::current_dir().map_err(user)?.join(path);
            return Err(user(format!(
                "Couldn't read file {}. Error was: The input file does not exist.",
                full.display()
            )));
        }
        read(path)
    }

    fn readSegments(file: &str) -> HtsResult<SimpleIntervalCollection> {
        // IntervalList uses HTSJDK's SAMException rather than GATK's UserException
        // when the file cannot be opened. This changes the pipeline's exit code.
        let list = IntervalList::fromFile(file).map_err(|e| {
            let class = if e
                .get_ref()
                .is_some_and(|source| source.is::<ruhtsjdk::htsjdk::tribble::TribbleException>())
            {
                "htsjdk.tribble.TribbleException"
            } else if e.kind() == std::io::ErrorKind::InvalidData {
                "java.lang.IllegalStateException"
            } else if e.kind() == std::io::ErrorKind::InvalidInput {
                "java.lang.IllegalArgumentException"
            } else {
                "htsjdk.samtools.SAMException"
            };
            Failure(3, format!("{class}: {e}"))
        })?;
        let metadata =
            SimpleLocatableMetadata::new(list.getHeader().getSequenceDictionary().clone());
        let records = list
            .getIntervals()
            .iter()
            .map(|i| {
                SimpleInterval::new(i.getContig(), i.getStart(), i.getEnd())
                    .map_err(illegalArgument)
            })
            .collect::<HtsResult<Vec<_>>>()?;
        SimpleIntervalCollection::new(&metadata, records)
    }

    fn new(args: &ParsedArguments, g: &SomaticGenotypingArgumentCollection) -> HtsResult<Self> {
        let mut copies = args
            .values("denoised-copy-ratios")
            .iter()
            .map(|p| Self::readFile(p, CopyRatioCollection::fromFile))
            .collect::<HtsResult<Vec<_>>>()?;
        let mut counts = args
            .values("allelic-counts")
            .iter()
            .map(|p| Self::readFile(p, AllelicCountCollection::fromFile))
            .collect::<HtsResult<Vec<_>>>()?;
        if counts.is_empty() {
            counts = copies
                .iter()
                .map(|s| AllelicCountCollection::new(s.getMetadata().clone(), Vec::new()))
                .collect::<HtsResult<_>>()?;
        } else if copies.is_empty() {
            copies = counts
                .iter()
                .map(|s| CopyRatioCollection::new(s.getMetadata().clone(), Vec::new()))
                .collect::<HtsResult<_>>()?;
        } else if copies
            .iter()
            .zip(&counts)
            .any(|(cr, af)| cr.getMetadata() != af.getMetadata())
        {
            return Err(illegalArgument("Metadata do not match."));
        }
        let normal = optionalFile(args, "normal-allelic-counts")
            .map(|p| Self::readFile(p, AllelicCountCollection::fromFile))
            .transpose()?;
        let segments = optionalFile(args, "segments").map(Self::readSegments).transpose()?;
        let cr = copies
            .first()
            .ok_or_else(|| illegalArgument("No case samples."))?;
        if copies[1..].iter().any(|other| {
            !cr.getRecords()
                .iter()
                .map(|r| r.getInterval())
                .eq(other.getRecords().iter().map(|r| r.getInterval()))
        }) {
            return Err(illegalArgument(
                "Copy-ratio intervals must be identical across all case samples.",
            ));
        }
        let coverage = SimpleIntervalCollection::new(
            cr.getMetadata(),
            cr.getRecords()
                .iter()
                .map(|r| r.getInterval().clone())
                .collect(),
        )?;
        let genotypingResult = genotypeHets(
            &counts,
            normal.as_ref(),
            &coverage,
            g.minTotalAlleleCountCase,
            g.minTotalAlleleCountNormal,
            g.genotypingHomozygousLogRatioThreshold,
            g.genotypingBaseErrorRate,
        )?;
        Ok(Self {
            denoisedCopyRatiosPerSample: copies,
            genotypingResult,
            segments,
        })
    }
}

impl JavaHash for CopyRatio {
    fn java_hash(&self) -> i32 {
        self.hashCode()
    }
}
impl JavaEq for CopyRatio {
    fn java_equals(&self, other: &Self) -> bool {
        self == other
    }
}

fn instanceMain(args: &[impl AsRef<OsStr>]) -> HtsResult<()> {
    let raw = args
        .iter()
        .map(|arg| {
            arg.as_ref()
                .to_str()
                .map(str::to_owned)
                .ok_or("Invalid UTF-8 argument")
        })
        .collect::<Result<Vec<_>, _>>()?;
    let parsed = CommandLineArgumentParser::new(FIELDS)
        .parseArguments(&raw)
        .map_err(|e| Failure(1, e.message))?;
    // Barclay converts numeric values and enforces their declared ranges
    // before CommandLineProgram validates the temporary directory.
    let (g, s, m) = ModelSegments::parseArguments(&parsed)?;
    crate::command_line_program_native::withVerbosity(parsed.get("verbosity"), || {
        let temp = parsed.get("tmp-dir").filter(|&value| {
            value != "null" || parsed.tags("tmp-dir").first().is_some_and(Option::is_some)
        });
        crate::command_line_program_native::checkTempDir(temp)?;
        ModelSegments::setModesAndValidateArguments(&parsed, g, s, m)?.doWork(&parsed)
    })
}

pub fn run_os(args: &[impl AsRef<OsStr>]) -> ExitCode {
    report(instanceMain(args))
}
