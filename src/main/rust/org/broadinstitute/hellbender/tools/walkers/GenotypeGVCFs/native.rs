//! Germline GenotypeGVCFs with a local GenomicsDB reader and indexed FASTA.
#![allow(non_snake_case)]

#[path = "command_line.rs"]
mod command_line;

use crate::{
    allele_frequency_calculator_native::AlleleFrequencyCalculator,
    failure::{Failure, HtsResult},
    gatk_tool_native,
    gatk_variant_context_utils_native::isSpanningDeletionOnly,
    genomicsdb_import_native_cli::initialize_intervals,
    genomicsdb_options::{GenomicsDBArgumentCollection, GenomicsDBOptions},
    genotype_gvcfs_engine_native::getVariantSubsetToProcess,
    genotype_gvcfs_header_native::setupVCFWriter,
    genotype_gvcfs_regenotype_native::GenotypeGVCFsEngine,
    genotyping_engine_native::GenotypingArguments,
    joint_arguments::{Action, GenotypeOptions, JointArguments},
    math_utils_native::{reciprocalEstimate, Log10Math},
    reference_confidence_variant_context_merger_native::{
        tryDiscardGenomicsDBBCFReference, tryDiscardGenomicsDBReference,
        GenomicsDBBCFReferenceCache, ReferenceBlock, ReferenceConfidenceVariantContextMerger,
    },
    reference_context_native::ReferenceContext,
    simple_interval::SimpleInterval,
    variant_annotator_engine_native::{InfoFieldAnnotation as Info, VariantAnnotatorEngine},
    variant_locus_walker_native::{Location, VariantLocusWalker},
};
use ruhtsjdk::htsjdk::{
    samtools::SAMSequenceDictionary,
    variant::{
        variantcontext::{
            writer::{Options, VariantContextWriter, VariantContextWriterBuilder},
            VariantContext,
        },
        vcf::VCFHeader,
    },
};
use rupicard_jdk::java::lang::{double, j_str::JStr, math};
use std::path::Path;

fn unsupported(what: &str) -> Failure {
    Failure(69, format!("Native GenotypeGVCFs cannot yet honor {what}"))
}
fn error(e: impl ToString) -> Failure {
    Failure(3, e.to_string())
}

fn number(args: &JointArguments, name: &str, default: f64) -> HtsResult<f64> {
    let Some(raw) = args.get(name) else {
        return Ok(default);
    };
    double::parseDouble(&JStr::from(raw)).map_err(|_| Failure(1, format!(
        "Argument {name} has a bad value: {raw}. Failure constructing 'Double' from the string '{raw}'."
    )))
}

fn sequences(dict: &SAMSequenceDictionary) -> HtsResult<Vec<(String, i32)>> {
    dict.getSequences()
        .iter()
        .map(|record| {
            let name = record
                .getSequenceName()
                .ok_or_else(|| error("Missing sequence name"))?;
            Ok((name.to_owned(), record.getSequenceLength()))
        })
        .collect()
}

fn transformTraversalIntervals(
    specs: &[String],
    dictionary: &[(String, i32)],
    span: bool,
) -> HtsResult<Vec<SimpleInterval>> {
    if specs.is_empty() {
        return Ok(vec![]);
    }
    if specs
        .iter()
        .any(|s| !s.contains(':') && Path::new(s).is_file())
    {
        return Err(unsupported("interval files"));
    }
    initialize_intervals(specs, dictionary, span)?
        .into_iter()
        .map(|(s, start, end)| SimpleInterval::new(Some(&s), start, end).map_err(error))
        .collect()
}

pub(crate) fn standardAnnotations() -> Vec<Info> {
    use Info::*;
    vec![
        BaseQualityRankSumTest,
        ChromosomeCounts,
        Coverage,
        ExcessHet,
        FisherStrand,
        InbreedingCoeff,
        MappingQualityRankSumTest,
        QualByDepth,
        RMSMappingQuality,
        ReadPosRankSumTest,
        StrandOddsRatio,
    ]
}

fn makeVariantAnnotations(args: &JointArguments) -> HtsResult<Vec<Info>> {
    use Info::*;
    for group in args.values("annotation-group") {
        if group != "StandardAnnotation" {
            return Err(unsupported(group));
        }
    }
    let mut selected = standardAnnotations();
    for name in args.values("annotation") {
        match name.as_str() {
            "AS_QualByDepth" if !selected.contains(&ASQualByDepth) => {
                selected.insert(0, ASQualByDepth)
            }
            "RawGtCount" if !selected.contains(&RawGtCount) => {
                let i = selected.len() - 2;
                selected.insert(i, RawGtCount);
            }
            "AS_QualByDepth"
            | "RawGtCount"
            | "BaseQualityRankSumTest"
            | "ChromosomeCounts"
            | "Coverage"
            | "DepthPerAlleleBySample"
            | "ExcessHet"
            | "FisherStrand"
            | "InbreedingCoeff"
            | "MappingQualityRankSumTest"
            | "QualByDepth"
            | "RMSMappingQuality"
            | "ReadPosRankSumTest"
            | "StrandOddsRatio" => (),
            _ => return Err(unsupported(name)),
        }
    }
    Ok(selected)
}

fn getGenomicsDBOptions<'a>(
    path: &'a str,
    options: &GenotypeOptions,
) -> HtsResult<GenomicsDBOptions<'a>> {
    let mut db = GenomicsDBArgumentCollection {
        maxDiploidAltAllelesThatCanBeGenotyped: options.max_genomicsdb_alternate_alleles,
        useBCFCodec: options.use_bcf_codec,
        ..Default::default()
    };
    GenomicsDBOptions::forGenotypeGVCFs(
        Some(path),
        &mut db,
        options.max_alternate_alleles,
        options.max_genotype_count,
    )
}

fn log10(x: f64) -> f64 {
    math::log10_with_reciprocal(x, reciprocalEstimate)
}

/// Keep the calling state, random generator, and one-shot warnings across
/// intervals. Force-output and ordinary calls use separate deletion histories.
struct Traversal<'a, W: FnMut(&str)> {
    reference: &'a mut ReferenceContext,
    outputHeader: &'a VCFHeader,
    merger: ReferenceConfidenceVariantContextMerger<'a>,
    annotationEngine: VariantAnnotatorEngine<'a, W>,
    gvcfEngine: GenotypeGVCFsEngine,
    writer: &'a mut dyn VariantContextWriter,
    includeNonVariants: bool,
    forceOutputIntervals: &'a [SimpleInterval],
}

impl<W: FnMut(&str)> Traversal<'_, W> {
    fn callRegion(
        &mut self,
        loc: Location<'_>,
        variants: &[VariantContext],
        base: u8,
        force: bool,
        warn: &mut impl FnMut(&str),
    ) -> HtsResult<()> {
        let Some(merged) = self.merger.merge(
            variants,
            loc.contig,
            loc.start,
            Some(base),
            true,
            false,
            false,
            warn,
        )?
        else {
            return Ok(());
        };
        if let Some(vc) = self.gvcfEngine.regenotypeVC(
            merged,
            force,
            self.outputHeader,
            &mut self.annotationEngine,
            warn,
        )? {
            if force || !isSpanningDeletionOnly(&vc) {
                self.writer.add(vc).map_err(error)?;
            }
        }
        Ok(())
    }

    fn apply(
        &mut self,
        loc: Location<'_>,
        variants: &[VariantContext],
        warn: &mut impl FnMut(&str),
    ) -> HtsResult<()> {
        let force = self.includeNonVariants
            || self.forceOutputIntervals.iter().any(|interval| {
                interval.getContig() == loc.contig
                    && interval.getStart() <= loc.end
                    && interval.getEnd() >= loc.start
            });
        let variants = getVariantSubsetToProcess(loc.start, variants, self.includeNonVariants)?;
        let base = self
            .reference
            .getBaseForInterval(loc.contig, loc.start, loc.end)?;
        self.callRegion(loc, variants, base, force, warn)
    }

    fn traverse(
        &mut self,
        walker: &VariantLocusWalker,
        intervals: &[SimpleInterval],
        bcf: bool,
        warn: &mut impl FnMut(&str),
    ) -> HtsResult<()> {
        if self.includeNonVariants || !self.forceOutputIntervals.is_empty() {
            return walker.traverseByLocus(intervals, |loc, vars| self.apply(loc, vars, warn));
        }
        let mut cache = GenomicsDBBCFReferenceCache::default();
        walker.traverseVariantSites(intervals, bcf, |loc, variant, header| {
            let base = self
                .reference
                .getBaseForInterval(loc.contig, loc.start, loc.end)?;
            let Some(vc) = variant else { return Ok(()) };
            // Only a non-emitting singleton can bypass the general merger.
            // The codec must still validate its fields and compute depth.
            let trial = if bcf {
                tryDiscardGenomicsDBBCFReference(vc, &mut cache)
            } else {
                tryDiscardGenomicsDBReference(vc, header)
            };
            let Err(vc) = trial else { return Ok(()) };
            if ReferenceBlock::prepare(&vc, header, false)?.is_some() {
                return Ok(());
            }
            self.callRegion(loc, std::slice::from_ref(&vc), base, false, warn)
        })
    }
}

pub fn run(args: &JointArguments) -> HtsResult<()> {
    if args.get("variant").is_some_and(|v| !v.starts_with("gendb://")) {
        let temp = crate::command_line_program_native::checkedTempPath(args.get("tmp-dir"))?;
        return crate::gkl_bgzf::with_temp_path(
            crate::gkl_bgzf::Level::Launcher,
            args.get("use-jdk-deflater") == Some("true"),
            temp.as_deref(),
            || execute(args),
        );
    }
    execute(args)
}

fn execute(args: &JointArguments) -> HtsResult<()> {
    let Action::Genotype(options) = &args.action else {
        return Err(unsupported("a non-genotype action"));
    };
    let inputName = args.get("variant").ok_or_else(|| error("Missing variant input"))?;
    let workspace = inputName.strip_prefix("gendb://");
    if workspace.is_some_and(|v| v.is_empty() || v.contains("://"))
        || (workspace.is_none() && inputName.contains("://") && !inputName.starts_with("file://"))
    {
        return Err(unsupported("remote inputs"));
    }
    let local = workspace.is_none();
    if args.has("input") {
        return Err(unsupported("additional read inputs"));
    }
    let output = args.get("output").ok_or_else(|| error("Missing output"))?;
    let compressed = local && cfg!(feature = "gkl-bgzf") && output.ends_with(".vcf.gz");
    if output.contains("://") || !(output.ends_with(".vcf") || compressed) {
        return Err(unsupported("output other than local uncompressed VCF"));
    }
    let enabled = |name: &str| args.get(name) == Some("true");
    let annotations = makeVariantAnnotations(args)?;
    let alleleSpecific = annotations.contains(&Info::ASQualByDepth);
    let annotateDiscovered = enabled("annotate-with-num-discovered-alleles");
    let math = Log10Math {
        exp: math::exp_f64, log10, factorialLog: commons_math::combinatorics::factorial_log,
        pow10: rupicard_core::picard::fingerprint::haplotype_probabilities_using_log_likelihoods::probability_pow10,
    };
    let af = AlleleFrequencyCalculator::makeCalculator(
        number(args, "heterozygosity", 0.001)?,
        number(args, "heterozygosity-stdev", 0.01)?,
        number(args, "indel-heterozygosity", 1.25e-4)?,
        options.sample_ploidy,
        math,
    );
    let mut opened = None;
    let inputs = gatk_tool_native::open_input_headers_with(args, |path| {
        let reference = ReferenceContext::new(path)?;
        let dict = sequences(reference.getSequenceDictionary()?)?;
        opened = Some((path.to_owned(), reference));
        Ok(dict)
    })?;
    let (path, mut reference) = opened.ok_or_else(|| error("Missing reference"))?;
    let walker = if let Some(workspace) = workspace {
        let db = getGenomicsDBOptions(
            path.to_str()
                .ok_or_else(|| error("Invalid reference path"))?,
            options,
        )?;
        VariantLocusWalker::initializeDrivingVariants(Path::new(workspace), db)?
    } else {
        VariantLocusWalker::initializeLocalDrivingVariants(
            inputName,
            args.has("intervals") || args.has("exclude-intervals"),
        )?
    };
    let input = walker.getHeaderForVariants()?;
    let dictionary = input.getSequenceDictionary().map_err(error)?;
    let driving = dictionary.as_ref().map(sequences).transpose()?;
    let features: Vec<_> = driving.as_deref().into_iter().collect();
    inputs.validate_sequence_dictionaries(driving.as_deref(), &features)?;
    let best = inputs
        .best_available(driving.as_deref(), &features)
        .ok_or_else(|| error("Missing sequence dictionary"))?;
    let mut intervals = if local && (args.has("intervals") || args.has("exclude-intervals")) {
        let dict = dictionary.as_ref().filter(|_| driving.as_deref() == Some(best))
            .unwrap_or(reference.getSequenceDictionary()?);
        let specs = args.values("intervals").iter().map(String::as_str).collect::<Vec<_>>();
        let resolved = crate::required_interval_argument_collection::resolveIntervals(
            &specs, &args.parsed, dict,
        )?;
        if options.merge_input_intervals {
            // resolveIntervals returns non-overlapping regions in dictionary
            // order, so contiguous runs cover every request for a contig.
            let mut spanning = Vec::new();
            for run in resolved.chunk_by(|a, b| a.getContig() == b.getContig()) {
                let sites = run.iter().map(|r| Some(r as &dyn crate::simple_interval::Locatable));
                if let Some(span) = crate::interval_utils::getSpanningInterval(Some(sites))
                    .map_err(error)?
                {
                    spanning.push(span);
                }
            }
            spanning
        } else {
            resolved
        }
    } else {
        transformTraversalIntervals(
            args.values("intervals"),
            best,
            options.merge_input_intervals,
        )?
    };
    let forced = args.values("force-output-intervals");
    if options.include_non_variant_sites && !forced.is_empty() {
        let message = concat!(
            "Force output (--force-output-intervals) is incompatible with including non-variants ",
            "(--include-non-variant-sites and --all-sites).  Use the latter to force genotyping at all sites ",
            "and the former to force genotyping only at given sites.In both cases, variant sites are genotyped as usual."
        );
        return Err(Failure(1, format!("Illegal argument value: {message}")));
    }
    let forced = transformTraversalIntervals(forced, driving.as_deref().unwrap_or(best), false)?;
    if intervals.is_empty() && (!local || options.include_non_variant_sites || !forced.is_empty()) {
        for (name, length) in best {
            intervals.push(SimpleInterval::new(Some(name), 1, *length).map_err(error)?);
        }
    }
    let metadata = command_line::get_default_tool_vcf_header_lines(args, options)?;
    let combined = options.keep_combined_raw_annotations;
    let header = setupVCFWriter(&input, &annotations, combined, annotateDiscovered, metadata)?;
    let mut builder = VariantContextWriterBuilder::new();
    builder.setOutputPath(output).map_err(error)?.clearOptions();
    if args.get("create-output-variant-index") != Some("false") {
        let dict = if driving.as_deref() == Some(best) {
            dictionary
        } else {
            Some(reference.getSequenceDictionary()?.clone())
        };
        builder
            .setReferenceDictionary(dict)
            .setOption(Options::INDEX_ON_THE_FLY);
    }
    if enabled("lenient") {
        builder.setOption(Options::ALLOW_MISSING_FIELDS_IN_HEADER);
    }
    if enabled("sites-only-vcf-output") {
        builder.setOption(Options::DO_NOT_WRITE_GENOTYPES);
    }
    builder.setCreateMD5(enabled("create-output-variant-md5"));
    let mut writer = builder.build().map_err(error)?;
    writer.writeHeader(&header).map_err(error)?;
    let warn = |message: &str| {
        if args.verbosity != "ERROR" {
            eprintln!("{message}");
        }
    };
    let mut rng = crate::utils::getRandomGenerator();
    let mut traversal = Traversal {
        reference: &mut reference,
        outputHeader: &header,
        merger: ReferenceConfidenceVariantContextMerger::new(&input, &annotations),
        annotationEngine: VariantAnnotatorEngine {
            infoAnnotations: &annotations,
            keepRawCombinedAnnotations: combined,
            rawAnnotationsToKeep: &[],
            allowOlderRawKeyValues: enabled("allow-old-rms-mapping-quality-annotation-data"),
            math,
            random: &mut rng,
            warnedInbreedingCoeff: false,
            warn,
        },
        gvcfEngine: GenotypeGVCFsEngine::new(
            af,
            GenotypingArguments {
                maxAlternateAlleles: options.max_alternate_alleles,
                doAlleleSpecificCalcs: alleleSpecific,
                annotateDiscovered,
            },
            options.standard_confidence_for_calling,
            false,
        ),
        writer: &mut writer,
        includeNonVariants: options.include_non_variant_sites,
        forceOutputIntervals: &forced,
    };
    let status = traversal.traverse(&walker, &intervals, !local && options.use_bcf_codec, &mut { warn });
    let close = writer.close().map_err(error);
    let close_reference = reference.close();
    status.and(close).and(close_reference).and(walker.close())
}
