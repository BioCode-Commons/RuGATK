//! Germline GenotypeGVCFs with a local GenomicsDB reader and indexed FASTA.
#![allow(non_snake_case)]

#[path = "command_line.rs"]
mod command_line;

use crate::{
    allele_frequency_calculator_native::AlleleFrequencyCalculator,
    failure::{Failure, HtsResult},
    gatk_tool_native,
    gatk_variant_context_utils_native::isSpanningDeletionOnly,
    genomicsdb_options::{GenomicsDBArgumentCollection, GenomicsDBOptions},
    genotype_gvcfs_engine_native::getVariantSubsetToProcess,
    genotype_gvcfs_header_native::setupVCFWriterWithDbsnp,
    genotype_gvcfs_regenotype_native::{GenotypeGVCFsEngine, VariantAnnotatorEngine as Annotations},
    genotyping_engine_native::GenotypingArguments,
    interval_filtering_vcf_writer_native::{detector, IntervalFilteringVcfWriter, Mode},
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
    samtools::{util::OverlapDetector, SAMSequenceDictionary},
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

fn writer_error(err: std::io::Error) -> Failure {
    use ruhtsjdk::htsjdk::samtools::util::RuntimeIOException;
    let Some(outer) = err.get_ref().and_then(|e| e.downcast_ref::<RuntimeIOException>()) else {
        return error(err);
    };
    // An MD5 sidecar may fail while closing the stream, before the
    // index writer runs. HTSJDK propagates that RuntimeIOException.
    let cause = outer.getCause()
        .and_then(|e| e.downcast_ref::<std::io::Error>())
        .and_then(|e| e.get_ref())
        .and_then(|e| e.downcast_ref::<RuntimeIOException>());
    error(cause.unwrap_or(outer).toString())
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

fn isSelected(
    name: &str,
    memberships: &[&str],
    groups: &[String],
    requested: &[String],
    disabled: &[String],
    disableDefaults: bool,
) -> bool {
    ((!disableDefaults && memberships.contains(&"StandardAnnotation"))
        || groups.iter().any(|g| memberships.contains(&g.as_str()))
        || requested.iter().any(|n| n == name))
        && !disabled.iter().any(|n| n == name)
}

/// Resolve the germline annotation descriptor shared by GenotypeGVCFs
/// and CombineGVCFs. Both default to StandardAnnotation.
pub(crate) fn makeVariantAnnotations(
    groups: &[String],
    requested: &[String],
    disabled: &[String],
    disableDefaults: bool,
    unsupported: impl Fn(&str) -> Failure,
) -> HtsResult<(Vec<Info>, bool)> {
    use crate::as_standard_annotation::MEMBERS;
    use Info::*;
    crate::gatk_annotation_plugin_native::validateAndResolvePlugins(requested, disabled, groups)?;
    for group in groups {
        if !matches!(group.as_str(), "StandardAnnotation" | "AS_StandardAnnotation") {
            return Err(unsupported(group));
        }
    }
    let mut selected = Vec::new();
    let mut alleleDepths = false;
    // The registry is in the same simple-class-name order as Java's
    // TreeSet. Group membership is applied before individual exclusions.
    for &(name, memberships) in crate::gatk_annotation_registry::ANNOTATIONS {
        if !isSelected(name, memberships, groups, requested, disabled, disableDefaults) {
            continue;
        }
        let info = match name {
            "BaseQualityRankSumTest" => BaseQualityRankSumTest,
            "ChromosomeCounts" => ChromosomeCounts,
            "Coverage" => Coverage,
            "DepthPerAlleleBySample" => {
                alleleDepths = true;
                continue;
            }
            "ExcessHet" => ExcessHet,
            "FisherStrand" => FisherStrand,
            "InbreedingCoeff" => InbreedingCoeff,
            "MappingQualityRankSumTest" => MappingQualityRankSumTest,
            "QualByDepth" => QualByDepth,
            "RMSMappingQuality" => RMSMappingQuality,
            "RawGtCount" => RawGtCount,
            "ReadPosRankSumTest" => ReadPosRankSumTest,
            "StrandOddsRatio" => StrandOddsRatio,
            _ => MEMBERS.iter().find(|(key, _)| *key == name)
                .map(|(_, info)| *info)
                .ok_or_else(|| unsupported(name))?,
        };
        selected.push(info);
    }
    Ok((selected, alleleDepths))
}

fn getAnnotationsToKeep(args: &JointArguments) -> HtsResult<Vec<String>> {
    use crate::gatk_vcf_constants::*;
    use ruhtsjdk::htsjdk::variant::vcf::VCFConstants;

    let mut keys = Vec::new();
    for name in args.values("keep-specific-combined-raw-annotation") {
        // getResolvedInstancesMap filters the discovered annotations to
        // those actually enabled, in particular after individual exclusions.
        let selected = crate::gatk_annotation_registry::ANNOTATIONS.iter().any(|(known, groups)| {
            *known == name && isSelected(
                name, groups,
                args.values("annotation-group"),
                args.values("annotation"),
                args.values("annotations-to-exclude"),
                args.get("disable-tool-default-annotations") == Some("true"),
            )
        });
        if !selected {
            return Err(Failure(2, format!(
                "Requested --keep-specific-combined-raw-annotation: {name} was not found in annotation list. Was it excluded with --annotations-to-exclude or not provided with --annotation?"
            )));
        }
        // VariantAnnotatorEngine asks for getKeyNames(), which can differ
        // from getRawKeyNames() even for reducible annotations.
        let names: &[&str] = match name.as_str() {
            "AS_BaseQualityRankSumTest" => &[AS_BASE_QUAL_RANK_SUM_KEY],
            "AS_FisherStrand" => &[AS_FISHER_STRAND_KEY],
            "AS_InbreedingCoeff" => &[AS_INBREEDING_COEFFICIENT_KEY],
            "AS_MappingQualityRankSumTest" => &[AS_MAP_QUAL_RANK_SUM_KEY],
            "AS_QualByDepth" => &[AS_QUAL_BY_DEPTH_KEY],
            "AS_RMSMappingQuality" => &[AS_RMS_MAPPING_QUALITY_KEY],
            "AS_ReadPosRankSumTest" => &[AS_READ_POS_RANK_SUM_KEY],
            "AS_StrandOddsRatio" => &[AS_STRAND_ODDS_RATIO_KEY],
            "BaseQualityRankSumTest" => &[BASE_QUAL_RANK_SUM_KEY],
            "ChromosomeCounts" => crate::chromosome_counts_native::getKeyNames(),
            "Coverage" => &[VCFConstants::DEPTH_KEY],
            "DepthPerAlleleBySample" => &[VCFConstants::GENOTYPE_ALLELE_DEPTHS],
            "ExcessHet" => &[EXCESS_HET_KEY],
            "FisherStrand" => &[FISHER_STRAND_KEY],
            "InbreedingCoeff" => &[INBREEDING_COEFFICIENT_KEY],
            "MappingQualityRankSumTest" => &[MAP_QUAL_RANK_SUM_KEY],
            "QualByDepth" => &[QUAL_BY_DEPTH_KEY],
            "RMSMappingQuality" => &[VCFConstants::RMS_MAPPING_QUALITY_KEY, RAW_MAPPING_QUALITY_WITH_DEPTH_KEY],
            "RawGtCount" => &[RAW_GENOTYPE_COUNT_KEY],
            "ReadPosRankSumTest" => &[READ_POS_RANK_SUM_KEY],
            "StrandOddsRatio" => &[STRAND_ODDS_RATIO_KEY],
            _ => return Err(unsupported(name)),
        };
        for &key in names {
            if !keys.iter().any(|k| k == key) {
                keys.push(key.to_owned());
            }
        }
    }
    Ok(keys)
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

pub(crate) fn log10(x: f64) -> f64 {
    math::log10_with_reciprocal(x, reciprocalEstimate)
}

/// Overlaps are applied at the end of annotateContext, including for
/// hom-ref sites, before the caller cleans up the polymorphic genotypes.
struct GermlineAnnotations<'a, W: FnMut(&str)> {
    engine: VariantAnnotatorEngine<'a, W>,
    #[cfg(feature = "gkl-bgzf")]
    overlaps: Option<crate::variant_annotator::VariantOverlapAnnotator>,
}

impl<W: FnMut(&str)> Annotations for GermlineAnnotations<'_, W> {
    fn finalizeAnnotations(
        &mut self,
        call: VariantContext,
        original: &VariantContext,
    ) -> HtsResult<VariantContext> {
        self.engine.finalizeAnnotations(call, original)
    }

    fn annotateContext(&mut self, vc: VariantContext, homRef: bool) -> HtsResult<VariantContext> {
        let annotated = self.engine.annotateContext(vc, homRef)?;
        #[cfg(feature = "gkl-bgzf")]
        if let Some(overlaps) = &mut self.overlaps {
            return overlaps.annotateOverlaps(annotated);
        }
        Ok(annotated)
    }
}

/// Keep the calling state, random generator, and one-shot warnings across
/// intervals. Force-output and ordinary calls use separate deletion histories.
struct Traversal<'a, W: FnMut(&str)> {
    reference: &'a mut ReferenceContext,
    outputHeader: &'a VCFHeader,
    merger: ReferenceConfidenceVariantContextMerger<'a>,
    annotationEngine: GermlineAnnotations<'a, W>,
    gvcfEngine: GenotypeGVCFsEngine,
    writer: &'a mut dyn VariantContextWriter,
    includeNonVariants: bool,
    forceOutputIntervals: Option<OverlapDetector<Location<'a>>>,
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
            || self.forceOutputIntervals.as_ref().is_some_and(|sites| sites.overlapsAny(&loc));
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
        if self.includeNonVariants || self.forceOutputIntervals.is_some() {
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
    if args.has("keep-combined-raw-annotations") && args.has("keep-specific-combined-raw-annotation") {
        return Err(Failure(1, "Argument 'keep-combined-raw-annotations' cannot be used in conjunction with argument(s) keep-specific-combined-raw-annotation".into()));
    }
    let mode = Mode::from_argument(args.get("variant-output-filtering").unwrap_or("ANYWHERE"))?;
    if args.has("variant-output-filtering") && args.has("only-output-calls-starting-in-intervals") {
        return Err(Failure(1, "Argument 'only-output-calls-starting-in-intervals' cannot be used in conjunction with argument(s) variant-output-filtering".into()));
    }
    // The launcher installs the same BGZF writer for a workspace and
    // a local driving VCF. Keep the scope through TBI and MD5 close.
    let temp = crate::command_line_program_native::checkedTempPath(args.get("tmp-dir"))?;
    crate::gkl_bgzf::with_temp_path(
        crate::gkl_bgzf::Level::Launcher,
        args.get("use-jdk-deflater") == Some("true"),
        temp.as_deref(),
        || execute(args, temp.as_deref(), mode),
    )
}

fn execute(args: &JointArguments, temp: Option<&Path>, mut mode: Mode) -> HtsResult<()> {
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
    let output = args.get("output").ok_or_else(|| error("Missing output"))?;
    let compressed = cfg!(feature = "gkl-bgzf") && output.ends_with(".vcf.gz");
    if output.contains("://") || !(output.ends_with(".vcf") || compressed) {
        return Err(unsupported("the requested variant output format or path"));
    }
    let enabled = |name: &str| args.get(name) == Some("true");
    let (annotations, alleleDepths) = makeVariantAnnotations(
        args.values("annotation-group"),
        args.values("annotation"),
        args.values("annotations-to-exclude"),
        enabled("disable-tool-default-annotations"),
        |name| unsupported(name),
    )?;
    let alleleSpecific = annotations.iter().any(|a| a.isAlleleSpecific());
    let annotateDiscovered = enabled("annotate-with-num-discovered-alleles");
    let math = genotypingMath();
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
    #[cfg(feature = "gkl-bgzf")]
    let dbsnp = crate::joint_arguments::dbsnp_argument_collection::DbsnpArgumentCollection::new(&args.parsed)?;
    let walker = if let Some(workspace) = workspace {
        if temp.is_some() && Path::new(workspace).exists() {
            crate::genomicsdb_import_native_cli::check_genomicsdb_tmp(temp)?;
        }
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
    #[cfg(feature = "gkl-bgzf")]
    let dbsnp_dictionary = dbsnp.getSequenceDictionary()?;
    #[cfg(not(feature = "gkl-bgzf"))]
    let dbsnp_dictionary: Option<Vec<(String, i32)>> = None;
    let features: Vec<_> = dbsnp_dictionary.as_deref().into_iter().chain(driving.as_deref()).collect();
    inputs.validate_sequence_dictionaries(driving.as_deref(), &features)?;
    let best = inputs
        .best_available(driving.as_deref(), &features)
        .ok_or_else(|| error("Missing sequence dictionary"))?;
    let specified = args.has("intervals") || args.has("exclude-intervals");
    let mut intervals = if specified {
        let dict = dictionary.as_ref().filter(|_| driving.as_deref() == Some(best))
            .unwrap_or(reference.getSequenceDictionary()?);
        args.traversal_intervals(dict, false)?
    } else {
        Vec::new()
    };
    if !specified && mode != Mode::Anywhere {
        return Err(Failure(1, "Argument -L or -XL was missing: Intervals are required if --variant-output-filtering was specified or if the tool uses interval filtering.".into()));
    }
    // onTraversalStart applies the deprecated flag after GATKTool's
    // missing-interval check, before creating the unfiltered writer.
    if enabled("only-output-calls-starting-in-intervals") {
        if args.verbosity != "ERROR" {
            eprintln!("The --only-output-calls-starting-in-intervals option is deprecated. Please use '--variant-output-filtering STARTS_IN' for an equivalent filtering.");
        }
        mode = Mode::StartsIn;
    }
    // The output filter sees the resolved intervals even when a traversal
    // spans the gaps between them. Resolve each input file only once.
    let spans = if specified && options.merge_input_intervals {
        Some(JointArguments::spanning_intervals(&intervals)?)
    } else {
        None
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
    let force_present = !forced.is_empty();
    let forced = if force_present {
        // Force-output uses the driving dictionary and UNION, ALL, 0
        // regardless of any -L, -XL or padding on the traversal itself.
        let specs = forced.iter().map(String::as_str).collect::<Vec<_>>();
        crate::required_interval_argument_collection::resolveIntervals(
            &specs, &Default::default(),
            dictionary.as_ref().unwrap_or(reference.getSequenceDictionary()?),
        )?
    } else {
        Vec::new()
    };
    // Like onTraversalStart, build the interval index once and distinguish
    // no force argument from a supplied file containing zero records.
    let forceOutputIntervals = if force_present {
        Some(detector(&forced)?)
    } else {
        None
    };
    if !specified && (options.include_non_variant_sites || force_present) {
        for (name, length) in best {
            intervals.push(SimpleInterval::new(Some(name), 1, *length).map_err(error)?);
        }
    }
    let metadata = command_line::get_default_tool_vcf_header_lines(args, options)?;
    let combined = options.keep_combined_raw_annotations;
    let rawAnnotationsToKeep = getAnnotationsToKeep(args)?;
    #[cfg(feature = "gkl-bgzf")]
    let overlaps = dbsnp.dbsnp.map(|source| {
        crate::variant_annotator::VariantOverlapAnnotator::new(&args.parsed, vec![source])
    }).transpose()?;
    let header = setupVCFWriterWithDbsnp(
        &input, &annotations, combined, alleleDepths, annotateDiscovered, metadata, args.get("dbsnp").is_some(),
    )?;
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
    let mut unfiltered = builder.build().map_err(writer_error)?;
    let mut filtered;
    let writer: &mut dyn VariantContextWriter = if mode == Mode::Anywhere {
        &mut unfiltered
    } else {
        if !specified {
            return Err(error("org.broadinstitute.hellbender.exceptions.GATKException: Cannot call getTraversalParameters() without specifying either intervals to include or exclude."));
        }
        filtered = IntervalFilteringVcfWriter::new(
            &mut unfiltered, &intervals, mode, matches!(args.verbosity, "INFO" | "DEBUG"),
        )?;
        &mut filtered
    };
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
        annotationEngine: GermlineAnnotations {
            engine: VariantAnnotatorEngine {
                infoAnnotations: &annotations,
                keepRawCombinedAnnotations: combined,
                rawAnnotationsToKeep: &rawAnnotationsToKeep,
                allowOlderRawKeyValues: enabled("allow-old-rms-mapping-quality-annotation-data"),
                math,
                random: &mut rng,
                warnedInbreedingCoeff: false,
                warn,
            },
            #[cfg(feature = "gkl-bgzf")]
            overlaps,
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
        writer,
        includeNonVariants: options.include_non_variant_sites,
        forceOutputIntervals,
    };
    // FeatureDataSource.setIntervalsForTraversal treats an empty list as
    // unrestricted for by-variant iteration. By-locus traversal instead uses
    // GATKTool.getTraversalIntervals, keeping an explicit empty list empty.
    let status = traversal.traverse(
        &walker, spans.as_deref().unwrap_or(&intervals), !local && options.use_bcf_codec,
        &mut { warn },
    );
    #[cfg(feature = "gkl-bgzf")]
    let status = status.and(traversal.annotationEngine.overlaps.as_mut()
        .map_or(Ok(()), |resource| resource.close()));
    let close = writer.close().map_err(writer_error);
    let close_reference = reference.close();
    status.and(close).and(close_reference).and(walker.close())
}

pub(crate) fn genotypingMath() -> Log10Math {
    Log10Math {
        exp: math::exp_f64, log10, factorialLog: commons_math::combinatorics::factorial_log,
        pow10: rupicard_core::picard::fingerprint::haplotype_probabilities_using_log_likelihoods::probability_pow10,
    }
}
