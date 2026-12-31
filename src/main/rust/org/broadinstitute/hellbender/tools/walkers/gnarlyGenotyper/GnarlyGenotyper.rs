//! GnarlyGenotyper traversal of reblocked germline gVCFs.
#![allow(non_snake_case)]

use crate::{
    apply_bqsr_unique_arguments::integer,
    command_line_program_native::warnEnabled,
    failure::{Failure, HtsResult},
    gatk_tool_native::sequences,
    gatk_variant_context_utils_native::isProperlyPolymorphic,
    gatk_vcf_constants::*,
    genomicsdb_options::{GenomicsDBArgumentCollection, GenomicsDBOptions},
    genotype_assignment_method::GenotypeAssignmentMethod,
    genotype_calculation_argument_collection as calculation,
    genotype_gvcfs_header_native::getVCFAnnotationDescriptions,
    gnarly_genotyper_engine::GnarlyGenotyperEngine,
    joint_arguments::dbsnp_argument_collection::{DbsnpArgumentCollection, ARGUMENT, DBSNP_LONG_NAME},
    one_shot_logger::OneShotLogger,
    reference_context_native::ReferenceContext,
    required_interval_argument_collection::resolveIntervals,
    simple_interval::{Locatable, SimpleInterval},
    variant_annotator_engine_native::InfoFieldAnnotation as Info,
    variant_locus_walker_native::VariantLocusWalker,
    variant_walker_base_native::{
        enabled, getDefaultToolVCFHeaderLines, internal, run_cli, writerError, VariantWalkerBase,
    },
};
use ruhtsjdk::htsjdk::variant::{
    variantcontext::{writer::VariantContextWriter, VariantContext, VariantContextBuilder},
    vcf::{
        VCFFilterHeaderLine, VCFHeader, VCFHeaderLineCount, VCFHeaderLineType as Type,
        VCFInfoHeaderLine, VCFReader, VCFStandardHeaderLines,
    },
};
use rupicard_barclay::argparser::command_line_argument_parser::{
    ArgumentSpec as Spec, ParsedArguments,
};
use rupicard_jdk::java::lang::{double, j_str::JStr};
use std::{ffi::OsStr, path::Path, process::ExitCode};

const FIELDS: &[Spec<'static>] = &[
    Spec::new("output", "O", false, false).required().taggable(),
    Spec::new("output-database-name", "output-db", false, false).taggable(),
    Spec::new("variant", "V", false, false)
        .required()
        .taggable(),
    Spec::new("reference", "R", false, false)
        .required()
        .taggable(),
    Spec::new("keep-all-sites", "", true, false),
    Spec::new("only-output-calls-starting-in-intervals", "", true, false),
    Spec::new("merge-input-intervals", "", true, false),
    Spec::new("strip-allele-specific-annotations", "strip-as", true, false),
    Spec::new("genomicsdb-use-bcf-codec", "", true, false),
    ARGUMENT,
];
const DECLARATIONS: &[(&str, Option<&str>)] = &[
    ("output", None),
    ("output-database-name", None),
    ("use-posteriors-to-calculate-qual", Some("false")),
    ("dont-use-dragstr-priors", Some("false")),
    ("use-new-qual-calculator", Some("true")),
    ("annotate-with-num-discovered-alleles", Some("false")),
    ("heterozygosity", Some("0.001")),
    ("indel-heterozygosity", Some("1.25E-4")),
    ("heterozygosity-stdev", Some("0.01")),
    (
        "standard-min-confidence-threshold-for-calling",
        Some("30.0"),
    ),
    ("max-alternate-alleles", Some("6")),
    ("max-genotype-count", Some("1024")),
    ("sample-ploidy", Some("2")),
    ("num-reference-samples-if-no-call", Some("0")),
    ("genotype-assignment-method", Some("USE_PLS_TO_ASSIGN")),
    ("keep-all-sites", Some("false")),
    ("only-output-calls-starting-in-intervals", Some("false")),
    ("merge-input-intervals", Some("false")),
    ("strip-allele-specific-annotations", Some("false")),
    ("genomicsdb-max-alternate-alleles", Some("50")),
    ("call-genotypes", Some("false")),
    ("genomicsdb-use-bcf-codec", Some("false")),
    ("genomicsdb-shared-posixfs-optimizations", Some("false")),
    ("genomicsdb-use-gcs-hdfs-connector", Some("false")),
    (DBSNP_LONG_NAME, None),
];

fn setupVCFWriter(
    input: &VCFHeader,
    args: &ParsedArguments,
    dbsnp: &DbsnpArgumentCollection,
) -> HtsResult<(VCFHeader, VCFHeader)> {
    let mut lines = input.getMetaDataInInputOrder();
    getDefaultToolVCFHeaderLines(&mut lines, args, "GnarlyGenotyper", DECLARATIONS)?;
    lines.retain(|line| !line.getKey().starts_with("GVCFBlock"));
    lines.push(
        VCFFilterHeaderLine::new(LOW_QUAL_FILTER_NAME, "Low quality")
            .map_err(internal)?
            .into(),
    );
    let mut standard = getVCFAnnotationDescriptions(
        &[
            Info::ChromosomeCounts,
            Info::FisherStrand,
            Info::StrandOddsRatio,
            Info::ExcessHet,
            Info::QualByDepth,
            Info::RMSMappingQuality,
            Info::Coverage,
            Info::RawGtCount,
        ],
        false,
    )?;
    // The standard FORMAT/AD description is not requested by GnarlyGenotyper.
    standard.pop();
    lines.extend(standard);
    lines.push(
        VCFInfoHeaderLine::new(
            AC_ADJUSTED_KEY,
            VCFHeaderLineCount::A,
            Type::Integer,
            "Allele count for each ALT, adjusted to represent high quality genotypes only",
        )
        .map_err(internal)?
        .into(),
    );
    lines.push(
        VCFInfoHeaderLine::new(
            SB_TABLE_KEY,
            4,
            Type::Integer,
            "Forward/reverse read counts for strand bias tests",
        )
        .map_err(internal)?
        .into(),
    );
    if input.hasInfoLine(AS_QUAL_KEY) || input.hasInfoLine(AS_RAW_QUAL_APPROX_KEY) {
        for (key,t,description) in [
    (AS_ALT_ALLELE_DEPTH_KEY,Type::Integer,"Allele-specific (informative) depth for alt alleles over variant genotypes; effectively sum of ADs"),
    (AS_BASE_QUAL_RANK_SUM_KEY,Type::Float,"allele specific Z-score from Wilcoxon rank sum test of each Alt Vs. Ref base qualities"),
    (AS_FISHER_STRAND_KEY,Type::Float,"allele specific phred-scaled p-value using Fisher's exact test to detect strand bias of each alt allele"),
    (AS_RMS_MAPPING_QUALITY_KEY,Type::Float,"Allele-specific RMS Mapping Quality"),
    (AS_MAP_QUAL_RANK_SUM_KEY,Type::Float,"Allele-specific Mapping Quality Rank Sum"),
    (AS_QUAL_BY_DEPTH_KEY,Type::Float,"Allele-specific Variant Confidence/Quality by Depth"),
    (AS_READ_POS_RANK_SUM_KEY,Type::Float,"allele specific Z-score from Wilcoxon rank sum test of each Alt vs. Ref read position bias"),
    (AS_STRAND_ODDS_RATIO_KEY,Type::Float,"Allele specific strand Odds Ratio of 2x|Alts| contingency table to detect allele specific strand bias"),
   ] {
     lines.push(VCFInfoHeaderLine::new(key,VCFHeaderLineCount::A,t,description).map_err(internal)?.into());
   }
    }
    // GnarlyGenotyper declares membership on both outputs. Its per-site
    // engine does not annotate the records against this feature source.
    if dbsnp.dbsnp.is_some() {
        lines.push(VCFStandardHeaderLines::getInfoLine("DB").map_err(internal)?.clone().into());
    }
    let mut samples = input.getGenotypeSamples().to_vec();
    samples.sort_by(|a, b| a.encode_utf16().cmp(b.encode_utf16()));
    let header = VCFHeader::fromMetaDataAndSamples(lines.clone(), samples).map_err(internal)?;
    Ok((header, VCFHeader::fromMetaData(lines)))
}

fn transformTraversalIntervals(ranges: &[SimpleInterval]) -> HtsResult<Vec<SimpleInterval>> {
    let mut spanning = Vec::new();
    for run in ranges.chunk_by(|a, b| a.getContig() == b.getContig()) {
        let sites = run.iter().map(|r| Some(r as &dyn Locatable));
        if let Some(span) =
            crate::interval_utils::getSpanningInterval(Some(sites)).map_err(internal)?
        {
            spanning.push(span);
        }
    }
    Ok(spanning)
}

static WARNING: OneShotLogger = OneShotLogger::new("GnarlyGenotyper");

struct GnarlyGenotyper<'a> {
    engine: GnarlyGenotyperEngine,
    vcfWriter: &'a mut dyn VariantContextWriter,
    annotationDatabaseWriter: Option<Box<dyn VariantContextWriter>>,
    outputIntervals: Option<&'a [SimpleInterval]>,
}
impl GnarlyGenotyper<'_> {
    fn apply(&mut self, vc: VariantContext) -> HtsResult<()> {
        let emit = self.outputIntervals.is_none_or(|intervals| {
            intervals.iter().any(|i| {
                i.getContig() == vc.getContig()
                    && i.getStart() <= vc.getStart()
                    && i.getEnd() >= vc.getStart()
            })
        });
        if !vc.isVariant()
            || !isProperlyPolymorphic(&vc)?
            || vc.getAttributeAsInt("DP", 0).map_err(internal)? == 0
        {
            if self.engine.keepAllSites && emit {
                self.vcfWriter
                    .add(GnarlyGenotyperEngine::lowQuality(&vc)?)
                    .map_err(writerError)?;
            }
            return Ok(());
        }
        if !vc.hasAttribute(RAW_QUAL_APPROX_KEY) {
            WARNING.warn(warnEnabled(),
                "At least one variant cannot be genotyped because it is missing the QUALapproxkey assigned by the ReblockGVCFs tool. GnarlyGenotyper output may be empty.");
            return Ok(());
        }
        let mut raw = self
            .annotationDatabaseWriter
            .as_ref()
            .map(|_| VariantContextBuilder::fromVariant(&vc));
        let called = self.engine.finalizeGenotype(&vc, raw.as_mut())?;
        if emit {
            if let (Some(writer), Some(builder)) = (self.annotationDatabaseWriter.as_mut(), raw) {
                writer
                    .add(builder.makeOwned().map_err(internal)?)
                    .map_err(writerError)?;
            }
            if let Some(variant) = called {
                self.vcfWriter.add(variant).map_err(writerError)?;
            }
        }
        Ok(())
    }
}
fn calculationFields() -> impl Iterator<Item = Spec<'static>> {
    // Restrict the shared collection to scalar arguments declared by this CLI.
    calculation::ARGUMENTS
        .iter()
        .copied()
        .filter(|field| field.name != calculation::SUPPORTING_CALLSET_LONG_NAME)
}

fn parseCalculationArguments(args: &ParsedArguments) -> HtsResult<(i32, i32)> {
    // Barclay constructs the entire argument collection. GnarlyGenotyper
    // only forwards maxAlternateAlleles and maxGenotypeCount. In particular,
    // standardConfidenceForCalling is recorded, not a second filter.
    let mut maxAlt = calculation::DEFAULT_MAX_ALTERNATE_ALLELES;
    let mut maxCount = calculation::DEFAULT_MAX_GENOTYPE_COUNT;
    for field in calculationFields() {
        let key = field.name;
        let Some(raw) = args.get(key) else {
            continue;
        };
        if raw == "null" {
            if matches!(key, "heterozygosity" | calculation::GENOTYPE_ASSIGNMENT_METHOD_LONG_NAME) {
                continue;
            }
            let label = if field.short.is_empty() {
                key.to_string()
            } else {
                format!("{}/{key}", field.short)
            };
            return Err(Failure(1, format!(
                "Illegal argument value: Argument '{label}' is not a nullable argument type."
            )));
        }
        match key {
            "heterozygosity" | "indel-heterozygosity" | "heterozygosity-stdev"
            | calculation::CALL_CONFIDENCE_LONG_NAME => {
                double::parseDouble(&JStr::from(raw)).map_err(|_| Failure(1, format!(
                    "Argument {key} has a bad value: {raw}. Failure constructing 'Double' from the string '{raw}'."
                )))?;
            }
            calculation::MAX_ALTERNATE_ALLELES_LONG_NAME => maxAlt = integer(key, raw)?,
            calculation::MAX_GENOTYPE_COUNT_LONG_NAME => maxCount = integer(key, raw)?,
            calculation::SAMPLE_PLOIDY_LONG_NAME | calculation::NUM_REF_SAMPLES_LONG_NAME => {
                integer(key, raw)?;
            }
            calculation::GENOTYPE_ASSIGNMENT_METHOD_LONG_NAME => {
                if GenotypeAssignmentMethod::valueOf(raw).is_none() {
                    let values = GenotypeAssignmentMethod::VALUES.map(|(_, value)| value);
                    return Err(Failure(1, format!(
                        "Argument {key} has a bad value: {raw}. '{raw}' is not a valid value for GenotypeAssignmentMethod. Allowed values are Possible values: {{{}}} ",
                        values.join(", ")
                    )));
                }
            }
            _ => {} // Boolean flags are already converted by Barclay.
        }
    }
    Ok((maxAlt, maxCount))
}

fn execute(args: &ParsedArguments) -> HtsResult<()> {
    let (maxAlt, maxCount) = parseCalculationArguments(args)?;
    let referenceName = args.get("reference").ok_or("Missing reference")?;
    let inputName = args.get("variant").ok_or("Missing variant")?;
    let reference = ReferenceContext::new(Path::new(referenceName))?;
    let dict = reference.getSequenceDictionary()?.clone();
    let dbsnp = DbsnpArgumentCollection::new(args)?;
    let specs = args
        .values("intervals")
        .iter()
        .map(String::as_str)
        .collect::<Vec<_>>();
    let limited = !specs.is_empty() || args.has("exclude-intervals");
    let walker = if let Some(path) = inputName.strip_prefix("gendb://") {
        let options = GenomicsDBOptions::new(
            Some(referenceName),
            GenomicsDBArgumentCollection {
                callGenotypes: true,
                maxDiploidAltAllelesThatCanBeGenotyped: maxAlt.wrapping_add(1),
                useBCFCodec: enabled(args, "genomicsdb-use-bcf-codec", false),
                ..Default::default()
            },
            maxAlt,
            maxCount,
        )?;
        VariantLocusWalker::initializeDrivingVariants(Path::new(path), options)?
    } else {
        VariantLocusWalker::initializeLocalDrivingVariants(inputName, limited)?
    };
    let input = walker.getHeaderForVariants()?;
    let drivingDictionary = input.getSequenceDictionary().map_err(internal)?;
    if !enabled(args, "disable-sequence-dictionary-validation", false) {
        if let Some(features) = dbsnp.getSequenceDictionary()? {
            crate::sequence_dictionary_utils::validateDictionaries(
                "reference", &sequences(&dict)?, "features", &features, false,
            )?;
        }
        if let Some(d) = &drivingDictionary {
            crate::sequence_dictionary_utils::validateDictionaries(
                "reference",
                &sequences(&dict)?,
                "variant",
                &sequences(d)?,
                false,
            )?;
        }
    }
    // resolveIntervals already selects the whole dictionary without -L.
    // The local reader uses one sequential iterator when unlimited.
    let intervals = if limited || inputName.starts_with("gendb://") {
        resolveIntervals(&specs, args, &dict)?
    } else {
        Vec::new()
    };
    let merged = enabled(args, "merge-input-intervals", false)
        .then(|| transformTraversalIntervals(&intervals))
        .transpose()?;
    let (header, dbHeader) = setupVCFWriter(&input, args, &dbsnp)?;
    // Both outputs use VariantWalkerBase's best available dictionary.
    // A reference can have a very different contig list from the input.
    let writerDictionary = || {
        VariantWalkerBase::defaultDictionary(drivingDictionary.as_ref(), Some(&dict))
    };
    let mut writer = VariantWalkerBase::createVCFWriterWithDictionary(
        args,
        &mut writerDictionary()?,
        args.get("output").unwrap(),
    )?;
    let db = args
        .get("output-database-name")
        .map(|path| {
            VariantWalkerBase::createVCFWriterWithDictionary(args, &mut writerDictionary()?, path)
        })
        .transpose()?;
    let mut tool = GnarlyGenotyper {
        engine: GnarlyGenotyperEngine {
            keepAllSites: enabled(args, "keep-all-sites", false),
            maxAltAllelesToOutput: maxAlt,
            stripASAnnotations: enabled(args, "strip-allele-specific-annotations", false),
        },
        vcfWriter: &mut *writer,
        annotationDatabaseWriter: db,
        outputIntervals: (limited
            && enabled(args, "only-output-calls-starting-in-intervals", false))
        .then_some(&intervals),
    };
    let status = (|| {
        tool.vcfWriter.writeHeader(&header).map_err(writerError)?;
        if let Some(db) = tool.annotationDatabaseWriter.as_mut() {
            db.writeHeader(&dbHeader).map_err(writerError)?;
        }
        walker.traverseByVariantOwned(merged.as_deref().unwrap_or(&intervals), |vc, _| {
            tool.apply(vc)
        })
    })();
    let closed = tool.vcfWriter.close().map_err(internal);
    let closedDB = tool
        .annotationDatabaseWriter
        .as_mut()
        .map(|db| db.close().map_err(internal))
        .transpose();
    let closedInput = walker.close();
    let closedReference = reference.close();
    status?;
    closed?;
    closedDB?;
    closedInput?;
    if let Some(mut source) = dbsnp.dbsnp {
        source.reader.close().map_err(internal)?;
    }
    closedReference
}

pub fn run_os(args: &[impl AsRef<OsStr>]) -> ExitCode {
    let mut fields = FIELDS.to_vec();
    fields.extend(calculationFields());
    run_cli(args, &fields, execute)
}
