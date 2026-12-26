//! CreateSomaticPanelOfNormals for an existing local cohort VCF.
#![allow(non_snake_case)]
use crate::{
    beta_binomial_distribution_native::{BetaBinomialDistribution, Observation},
    beta_distribution_shape::BetaDistributionShape,
    copy_ratio_segment::doubleStreamSum,
    failure::{Failure, HtsResult},
    feature_data_source_native::variant_track::FeatureDataSource,
    optimization_utils_native::max_with_tolerances,
    queryname_sam::exception,
    variant_walker_base_native::{
        getDefaultToolVCFHeaderLines, internal, run_cli, writerError, VariantWalkerBase,
        DEFAULT_DRIVING_VARIANTS_LOOKAHEAD_BASES,
    },
};
use commons_math::distribution::BinomialDistribution;
use ruhtsjdk::htsjdk::variant::{
    variantcontext::{
        writer::VariantContextWriter, Allele, VariantAttribute, VariantContext, VariantContextBuilder,
    },
    vcf::{VCFHeader, VCFHeaderLine, VCFHeaderLineType, VCFInfoHeaderLine},
};
use rupicard_barclay::argparser::command_line_argument_parser::{
    ArgumentSpec as Spec, ParsedArguments,
};
use rupicard_jdk::java::lang::{double, integer::parseInt, j_str::JStr};
use std::{ffi::OsStr, process::ExitCode};

const TOOL: &str = "CreateSomaticPanelOfNormals";
const MIN_SAMPLE_COUNT_LONG_NAME: &str = "min-sample-count";
const MAX_GERMLINE_PROBABILITY_LONG_NAME: &str = "max-germline-probability";
const FRACTION_INFO_FIELD: &str = "FRACTION";
const BETA_SHAPE_INFO_FIELD: &str = "BETA";
const ARTIFACT_PRIOR: f64 = 0.001;
const ARTIFACT_ALPHA: f64 = 1.;
const ARTIFACT_BETA: f64 = 7.;
const NEGLIGIBLE_ALLELE_FREQUENCY: f64 = 1e-8;
const OPTIONS: &[Spec<'static>] = &[
    Spec::new(MIN_SAMPLE_COUNT_LONG_NAME, "", false, false),
    Spec::new("output", "O", false, false).required(),
    Spec::new("germline-resource", "", false, false).taggable(),
    Spec::new(MAX_GERMLINE_PROBABILITY_LONG_NAME, "", false, false),
    Spec::new("genomicsdb-max-alternate-alleles", "", false, false),
    Spec::new("call-genotypes", "", true, false),
    Spec::new("genomicsdb-use-bcf-codec", "", true, false),
    Spec::new("genomicsdb-shared-posixfs-optimizations", "", true, false),
    Spec::new("genomicsdb-use-gcs-hdfs-connector", "", true, false),
];

fn onTraversalStart(input: &VCFHeader, args: &ParsedArguments<'_>) -> HtsResult<VCFHeader> {
    let mut lines = Vec::new();
    getDefaultToolVCFHeaderLines(&mut lines, args, TOOL, &[
        (MIN_SAMPLE_COUNT_LONG_NAME, Some("2")), ("output", None), ("germline-resource", None),
        (MAX_GERMLINE_PROBABILITY_LONG_NAME, Some("0.5")),
        ("genomicsdb-max-alternate-alleles", Some("50")), ("call-genotypes", Some("false")),
        ("genomicsdb-use-bcf-codec", Some("false")),
        ("genomicsdb-shared-posixfs-optimizations", Some("false")),
        ("genomicsdb-use-gcs-hdfs-connector", Some("false")),
    ])?;
    for (key, count, description) in [
        (FRACTION_INFO_FIELD, 1, "Fraction of samples exhibiting artifact"),
        (BETA_SHAPE_INFO_FIELD, 2, "Beta distribution parameters to fit artifact allele fractions"),
    ] {
        lines.push(VCFInfoHeaderLine::new(key, count, VCFHeaderLineType::Float, description)
            .map_err(internal)?.into());
    }
    for sample in input.getGenotypeSamples() {
        lines.push(VCFHeaderLine::new("normal_sample", sample).map_err(internal)?.into());
    }
    let mut header = VCFHeader::fromMetaData(lines);
    if let Some(dictionary) = input.getSequenceDictionary().map_err(internal)? {
        header.setSequenceDictionary(&dictionary).map_err(internal)?;
    }
    Ok(header)
}

fn germlineProbability(af: f64, alt: i32, total: i32) -> HtsResult<f64> {
    if af < NEGLIGIBLE_ALLELE_FREQUENCY || af > 1.0 {
        return Ok(0.);
    }
    let hetPrior = af * (1. - af) * 2.;
    let homPrior = af * af;
    let hetLikelihood = BinomialDistribution::new(total, 0.5).map_err(internal)?.probability_35(alt);
    let homLikelihood = BinomialDistribution::new(total, 0.98).map_err(internal)?.probability_35(alt);
    let artifactLikelihood = BetaBinomialDistribution::new(ARTIFACT_ALPHA, ARTIFACT_BETA)?
        .probability(&Observation::new(total, alt)?);
    let germline = hetPrior * hetLikelihood + homPrior * homLikelihood;
    let sum = germline + ARTIFACT_PRIOR * artifactLikelihood;
    if sum.is_nan() {
        return Err(exception("java.lang.IllegalArgumentException",
            "Values in probability array sum to a negative number NaN"));
    }
    Ok(if sum < 0. { 0. } else { germline / sum })
}

fn altCount(ad: &[i32]) -> HtsResult<(i32, i32)> {
    let reference = *ad.first().ok_or_else(|| exception(
        "java.lang.ArrayIndexOutOfBoundsException", "Index 0 out of bounds for length 0"
    ))?;
    Ok((ad.iter().copied().fold(0i32, i32::wrapping_add).wrapping_sub(reference), reference))
}

fn hasArtifact((alt, reference): (i32, i32), af: f64, max: f64) -> HtsResult<bool> {
    Ok(alt != 0 && germlineProbability(af, alt, alt.wrapping_add(reference))? < max)
}

fn fitBeta(counts: &[(i32, i32)]) -> HtsResult<BetaDistributionShape> {
    let (mut totalAlt, mut totalRef) = (0i32, 0i32);
    let mut observations = Vec::with_capacity(counts.len());
    for &(alt, reference) in counts {
        totalAlt = totalAlt.wrapping_add(alt);
        totalRef = totalRef.wrapping_add(reference);
        observations.push(Observation::new(alt.wrapping_add(reference), alt)?);
    }
    let denominator = f64::from(totalAlt.min(totalRef).wrapping_add(1));
    let baseAlpha = (f64::from(totalAlt) + 1.) / denominator;
    let baseBeta = (f64::from(totalRef) + 1.) / denominator;
    let logLikelihood = |s: f64| {
        let distribution = BetaBinomialDistribution::new(baseAlpha * s, baseBeta * s)?;
        Ok(doubleStreamSum(observations.iter().map(|x| distribution.logProbability(x))))
    };
    let scale = max_with_tolerances(logLikelihood, 0.01, 100., 1., 0.01, 0.1, 100)?.point;
    BetaDistributionShape::new(baseAlpha * scale, baseBeta * scale)
}

struct CreateSomaticPanelOfNormals {
    minSampleCount: i32,
    maxGermlineProbability: f64,
    numSamples: i32,
    germlineResource: Option<FeatureDataSource>,
    altAndRefCounts: Vec<(i32, i32)>,
}

impl CreateSomaticPanelOfNormals {
    fn apply(&mut self, vc: VariantContext, writer: &mut dyn VariantContextWriter) -> HtsResult<()> {
        if vc.getNAlleles() == 1 || (vc.getNAlleles() == 2 &&
            vc.getAlternateAllele(0).map_err(internal)?.basesMatchAllele(&Allele::SPAN_DEL))
        {
            return Ok(());
        }
        let mut germlineAF = 0.;
        if let Some(resource) = &mut self.germlineResource {
            let mut germline = resource.getValues(vc.getContig(), vc.getStart(), vc.getEnd(),
                DEFAULT_DRIVING_VARIANTS_LOOKAHEAD_BASES)?;
            if let Some(first) = germline.next() {
                let values = crate::mutect2_engine_native::getAttributeAsDoubleList(first, "AF", 0.)?;
                germlineAF = doubleStreamSum(values.into_iter());
            }
        }
        let calls = vc.getGenotypes().getGenotypes().map_err(internal)?;
        // GATK bypasses germline filtering at multiallelic sites. A sample
        // lacking AD still contributes to FRACTION there, but never to the fit.
        let multi = vc.getNAlleles() > 2;
        if multi && (calls.len() as i32) < self.minSampleCount {
            return Ok(());
        }
        let counts = &mut self.altAndRefCounts;
        counts.clear();
        for g in calls {
            if let Some(ad) = g.getAD() {
                let pair = altCount(ad)?;
                if multi || hasArtifact(pair, germlineAF, self.maxGermlineProbability)? {
                    counts.push(pair);
                }
            }
        }
        let count = if multi { calls.len() } else { counts.len() } as i32;
        if count < self.minSampleCount {
            return Ok(());
        }
        let fraction = f64::from(count) / f64::from(self.numSamples);
        let shape = fitBeta(counts)?;
        let mut builder = VariantContextBuilder::withLocation(
            vc.getSource().unwrap_or_default(), vc.getContig(), i64::from(vc.getStart()),
            i64::from(vc.getEnd()), vc.getAlleles(),
        );
        builder.attribute(FRACTION_INFO_FIELD, VariantAttribute::Double(fraction))
            .attribute(BETA_SHAPE_INFO_FIELD, VariantAttribute::Doubles(vec![shape.getAlpha(), shape.getBeta()]));
        writer.add(builder.makeOwned().map_err(internal)?).map_err(writerError)
    }
}

fn execute(args: &ParsedArguments<'_>) -> HtsResult<()> {
    let integer = |name: &str, default| match args.get(name) {
        None => Ok(default),
        Some(s) => parseInt(&JStr::from(s)).map_err(|_| Failure(1, format!(
            "Argument {name} has a bad value: {s}. Failure constructing 'Integer' from the string '{s}'."
        ))),
    };
    let minSampleCount = integer(MIN_SAMPLE_COUNT_LONG_NAME, 2)?;
    let maxGermlineProbability = match args.get(MAX_GERMLINE_PROBABILITY_LONG_NAME) {
        None => 0.5,
        Some(s) => double::parseDouble(&JStr::from(s)).map_err(|_| Failure(1, format!(
            "Argument {MAX_GERMLINE_PROBABILITY_LONG_NAME} has a bad value: {s}. Failure constructing 'Double' from the string '{s}'."
        )))?,
    };
    integer("genomicsdb-max-alternate-alleles", 50)?;
    if ["variant", "germline-resource"].iter().any(|key|
        args.get(key).is_some_and(|s| s.starts_with("gendb://")))
    {
        return Err(Failure(69, format!("{TOOL} requires local VCF input in this build.")));
    }
    let mut resources = Vec::new();
    let mut walker = VariantWalkerBase::new(args, &mut resources)?;
    let header = onTraversalStart(walker.getHeaderForVariants(), args)?;
    let numSamples = walker.getHeaderForVariants().getNGenotypeSamples();
    let mut tool = CreateSomaticPanelOfNormals {
        minSampleCount, maxGermlineProbability, numSamples,
        germlineResource: resources.pop(), altAndRefCounts: Vec::new(),
    };
    let mut writer = walker.createVCFWriter(args)?;
    let status = writer.writeHeader(&header).map_err(writerError)
        .and_then(|()| walker.traverse(|vc| tool.apply(vc, &mut *writer)));
    let closed = writer.close().map_err(internal);
    status?;
    closed?;
    walker.close()?;
    println!("Tool returned:\nSUCCESS");
    Ok(())
}

pub fn run_os(args: &[impl AsRef<OsStr>]) -> ExitCode {
    run_cli(args, OPTIONS, execute)
}
