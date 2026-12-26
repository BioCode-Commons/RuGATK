//! CalculateGenotypePosteriors with local diploid population callsets.
#![allow(non_snake_case)]
use crate::{
    apply_bqsr_unique_arguments::integer,
    command_line_program_native::warnEnabled,
    failure::{Failure, HtsResult},
    feature_data_source_native::variant_track::FeatureDataSource,
    posterior_probabilities_utils_native::{
        calculatePosteriorProbs, PosteriorProbabilitiesOptions,
    },
    variant_walker::native::user,
    variant_walker_base_native::{
        enabled, getDefaultToolVCFHeaderLines, internal, run_cli, writerError, VariantWalkerBase,
        DEFAULT_DRIVING_VARIANTS_LOOKAHEAD_BASES,
    },
};
use ruhtsjdk::htsjdk::variant::{
    variantcontext::{
        writer::VariantContextWriter, VariantContext as VC, VariantContextBuilder,
        VariantContextUtils,
    },
    vcf::{
        VCFFormatHeaderLine, VCFHeader, VCFHeaderLineCount as Count, VCFHeaderLineType as Type,
        VCFInfoHeaderLine, VCFStandardHeaderLines, VCFUtils,
    },
};
use rupicard_barclay::argparser::command_line_argument_parser::{
    ArgumentSpec as Spec, ParsedArguments,
};
use rupicard_jdk::java::lang::{double, j_str::JStr};
use std::{ffi::OsStr, process::ExitCode};

const SUPPORTING: &str = "supporting-callsets";
const NUM_REF: &str = "num-reference-samples-if-no-call";
const OPTIONS: &[Spec<'static>] = &[
    Spec::new(SUPPORTING, "supporting", false, true).taggable(),
    Spec::new("output", "O", false, false).required().taggable(),
    Spec::new("global-prior-snp", "", false, false),
    Spec::new("global-prior-indel", "", false, false),
    Spec::new("de-novo-prior", "", false, false),
    Spec::new(NUM_REF, "", false, false),
    Spec::new("default-to-allele-count", "", true, false),
    Spec::new("ignore-input-samples", "", true, false),
    Spec::new("discovered-allele-count-priors-off", "", true, false),
    Spec::new("use-flat-priors-for-indels", "skipIndels", true, false),
    Spec::new("skip-population-priors", "", true, false),
    Spec::new("skip-family-priors", "", true, false),
    Spec::new("pedigree", "ped", false, false),
];
const DEFAULTS: &[(&str, Option<&str>)] = &[
    (SUPPORTING, None),
    ("output", None),
    ("global-prior-snp", Some("0.001")),
    ("global-prior-indel", Some("0.001")),
    ("de-novo-prior", Some("1.0E-6")),
    (NUM_REF, Some("0")),
    ("default-to-allele-count", Some("false")),
    ("ignore-input-samples", Some("false")),
    ("discovered-allele-count-priors-off", Some("false")),
    ("use-flat-priors-for-indels", Some("false")),
    ("skip-population-priors", Some("false")),
    ("skip-family-priors", Some("false")),
    ("pedigree", None),
];
fn number(args: &ParsedArguments, key: &str, default: f64) -> HtsResult<f64> {
    let Some(raw) = args.get(key) else {
        return Ok(default);
    };
    double::parseDouble(&JStr::from(raw)).map_err(|_|Failure(1,format!("Argument {key} has a bad value: {raw}. Failure constructing 'Double' from the string '{raw}'.")))
}
fn onTraversalStart(args: &ParsedArguments, header: &VCFHeader) -> HtsResult<VCFHeader> {
    if !enabled(args, "skip-family-priors", false) && warnEnabled() {
        eprintln!("WARN  CalculateGenotypePosteriors - No PED file passed or no *non-skipped* trios found in PED file. Skipping family priors.");
    }
    if !header.hasGenotypingData() {
        return Err(user("Bad input: VCF has no genotypes"));
    }
    if let Some(mle) = header.getInfoHeaderLine("MLEAC") {
        if mle.getCountType() != Count::A {
            return Err(user("Bad input: VCF does not have a properly formatted MLEAC field: the count type should be \"A\""));
        }
        if mle.getType() != Type::Integer {
            return Err(user("Bad input: VCF does not have a properly formatted MLEAC field: the field type should be \"Integer\""));
        }
    }
    let mut samples = header.getGenotypeSamples().to_vec();
    samples.sort_by(|a, b| a.encode_utf16().cmp(b.encode_utf16()));
    let mut lines = VCFUtils::smartMergeHeaders(&mut [header.clone()], true).map_err(internal)?;
    for key in ["AC", "AF", "AN"] {
        lines.push(
            VCFStandardHeaderLines::getInfoLine(key)
                .map_err(internal)?
                .clone()
                .into(),
        );
    }
    lines.push(
        VCFFormatHeaderLine::new(
            "PP",
            Count::G,
            Type::Integer,
            "Phred-scaled Posterior Genotype Probabilities",
        )
        .map_err(internal)?
        .into(),
    );
    lines.push(
        VCFInfoHeaderLine::new("PG", Count::G, Type::Integer, "Genotype Likelihood Prior")
            .map_err(internal)?
            .into(),
    );
    getDefaultToolVCFHeaderLines(&mut lines, args, "CalculateGenotypePosteriors", DEFAULTS)?;
    VCFHeader::fromMetaDataAndSamples(lines, samples).map_err(internal)
}
struct CalculateGenotypePosteriors {
    supportVariants: Vec<FeatureDataSource>,
    options: PosteriorProbabilitiesOptions,
    numRefIfMissing: i32,
    skipPopulationPriors: bool,
}
impl CalculateGenotypePosteriors {
    fn apply(&mut self, variant: VC, writer: &mut dyn VariantContextWriter) -> HtsResult<()> {
        let mut resources = Vec::new();
        for input in &mut self.supportVariants {
            let matches = input.getValues(
                variant.getContig(),
                variant.getStart(),
                variant.getEnd(),
                DEFAULT_DRIVING_VARIANTS_LOOKAHEAD_BASES,
            )?;
            resources.extend(matches.filter(|other| other.getStart() == variant.getStart()));
        }
        // GATK updates chromosome counts even when no population prior is used.
        let mut builder = VariantContextBuilder::fromVariant(&variant);
        VariantContextUtils::calculateChromosomeCountsForBuilder(&mut builder, false)
            .map_err(internal)?;
        let vc_familyPriors = builder.make().map_err(internal)?;
        let vc_bothPriors = if self.skipPopulationPriors {
            vc_familyPriors
        } else {
            calculatePosteriorProbs(
                &vc_familyPriors,
                &resources,
                if resources.is_empty() {
                    self.numRefIfMissing
                } else {
                    0
                },
                &self.options,
            )?
        };
        writer.add(vc_bothPriors).map_err(writerError)
    }
}
fn execute(args: &ParsedArguments) -> HtsResult<()> {
    if args.has("pedigree") {
        return Err(Failure(
            69,
            "Pedigree priors are unavailable in this build.".into(),
        ));
    }
    let options = PosteriorProbabilitiesOptions {
        snpPriorDirichlet: number(args, "global-prior-snp", 0.001)?,
        indelPriorDirichlet: number(args, "global-prior-indel", 0.001)?,
        useInputSamplesAlleleCounts: !enabled(args, "ignore-input-samples", false),
        useMLEAC: !enabled(args, "default-to-allele-count", false),
        ignoreInputSamplesForMissingResources: enabled(
            args,
            "discovered-allele-count-priors-off",
            false,
        ),
        useFlatPriorsForIndels: enabled(args, "use-flat-priors-for-indels", false),
    };
    number(args, "de-novo-prior", 1e-6)?;
    let numRefIfMissing = args
        .get(NUM_REF)
        .map(|s| integer(NUM_REF, s))
        .transpose()?
        .unwrap_or_default();
    let mut state = CalculateGenotypePosteriors {
        options,
        numRefIfMissing,
        supportVariants: Vec::new(),
        skipPopulationPriors: enabled(args, "skip-population-priors", false),
    };
    let mut walker = VariantWalkerBase::new(args, &mut state.supportVariants)?;
    let mut writer = walker.createVCFWriter(args)?;
    let status = onTraversalStart(args, walker.getHeaderForVariants())
        .and_then(|header| writer.writeHeader(&header).map_err(writerError))
        .and_then(|_| walker.traverse(|vc| state.apply(vc, &mut *writer)));
    let closed = writer.close().map_err(internal);
    status?;
    closed?;
    walker.close()
}
pub fn run_os(args: &[impl AsRef<OsStr>]) -> ExitCode {
    run_cli(args, OPTIONS, execute)
}
