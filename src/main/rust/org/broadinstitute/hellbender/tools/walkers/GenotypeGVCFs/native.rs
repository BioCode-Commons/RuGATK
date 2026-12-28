//! GenotypeGVCFs with a local GenomicsDB reader and indexed FASTA.
#![allow(non_snake_case)]

#[path = "command_line.rs"]
mod command_line;

#[cfg(all(feature = "gkl-bgzf", not(feature = "htsjdk-jni")))]
use crate::tandem_repeat_native as tandem_repeat;

use crate::{
    allele_frequency_calculator_native::AlleleFrequencyCalculator,
    failure::{Failure, HtsResult},
    gatk_annotation_argument_collection::GATKAnnotationArgumentCollection,
    gatk_annotation_registry::annotation::{
        Annotation, StandardAnnotation, StandardFlowBasedAnnotation, StandardHCAnnotation,
        StandardMutectAnnotation, JumboGenotypeAnnotation, JumboInfoAnnotation,
    },
    gatk_tool_native,
    gatk_variant_context_utils_native::isSpanningDeletionOnly,
    genomicsdb_options::{GenomicsDBArgumentCollection, GenomicsDBOptions},
    genotype_gvcfs_annotation_argument_collection::GenotypeGVCFsAnnotationArgumentCollection as AnnotationArgs,
    genotype_gvcfs_engine_native::getVariantSubsetToProcess,
    genotype_gvcfs_header_native::{setupVCFWriterWithDbsnp, GenotypeAnnotations},
    genotype_gvcfs_regenotype_native::{GenotypeGVCFsEngine, VariantAnnotatorEngine as Annotations},
    genotyping_engine_native::GenotypingArguments,
    interval_filtering_vcf_writer_native::{detector, IntervalFilteringVcfWriter, Mode},
    joint_arguments::{Action, JointArguments},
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
    enableAll: bool,
) -> bool {
    (enableAll || (!disableDefaults && StandardAnnotation::isMember(memberships))
        || groups.iter().any(|g| memberships.contains(&g.as_str()))
        || requested.iter().any(|n| n == name))
        && !disabled.iter().any(|n| n == name)
}

/// Resolve the germline annotation descriptor shared by GenotypeGVCFs
/// and CombineGVCFs. Both default to StandardAnnotation.
pub(crate) fn makeVariantAnnotations(
    selection: &impl GATKAnnotationArgumentCollection,
    mut resolved: impl FnMut(&'static str),
    unsupported: impl Fn(&str) -> Failure,
) -> HtsResult<(Vec<Info>, GenotypeAnnotations)> {
    use crate::as_standard_annotation::MEMBERS;
    use Info::*;
    let groups = selection.getUserEnabledAnnotationGroups();
    let requested = selection.getUserEnabledAnnotationNames();
    let disabled = selection.getUserDisabledAnnotationNames();
    let disableDefaults = selection.getDisableToolDefaultAnnotations();
    let enableAll = selection.getEnableAllAnnotations();
    crate::gatk_annotation_plugin_native::validateAndResolvePlugins(requested, disabled, groups)?;
    for group in groups {
        // Apply individual exclusions before deciding whether a requested
        // group still contains annotations that need unavailable evidence.
        if !matches!(group.as_str(), StandardAnnotation::NAME | "AS_StandardAnnotation"
            | StandardHCAnnotation::NAME | StandardMutectAnnotation::NAME
            | StandardFlowBasedAnnotation::NAME | JumboInfoAnnotation::NAME
            | JumboGenotypeAnnotation::NAME | "ReducibleAnnotation" | "GenotypeAnnotation"
            | "AlleleSpecificAnnotation" | "InfoFieldAnnotation" | "VariantAnnotation") {
            return Err(unsupported(group));
        }
    }
    let mut selected = Vec::new();
    let mut genotypes = GenotypeAnnotations::default();
    // The registry is in the same simple-class-name order as Java's
    // TreeSet. Group membership is applied before individual exclusions.
    for &(name, memberships) in crate::gatk_annotation_registry::ANNOTATIONS {
        if !isSelected(name, memberships, groups, requested, disabled, disableDefaults, enableAll) {
            continue;
        }
        resolved(name);
        #[cfg(all(feature = "gkl-bgzf", not(feature = "htsjdk-jni")))]
        if JumboInfoAnnotation::isMember(memberships) {
            match name {
                "AssemblyComplexity" => genotypes.assemblyComplexity = true,
                "HaplotypeFilteringAnnotation" => genotypes.haplotypeFiltering = true,
                _ => return Err(unsupported(name)),
            }
            continue;
        }
        #[cfg(all(feature = "gkl-bgzf", not(feature = "htsjdk-jni")))]
        if StandardMutectAnnotation::isMember(memberships) {
            let field = match name {
                "AS_StrandBiasMutectAnnotation" => Some(&mut genotypes.asStrandBias),
                "BaseQuality" => Some(&mut genotypes.baseQuality),
                "FragmentDepthPerAlleleBySample" => Some(&mut genotypes.fragmentDepth),
                "FragmentLength" => Some(&mut genotypes.fragmentLength),
                "MappingQuality" => Some(&mut genotypes.mappingQuality),
                "OrientationBiasReadCounts" => Some(&mut genotypes.orientationBias),
                "ReadPosition" => Some(&mut genotypes.readPosition),
                "StrandBiasBySample" => Some(&mut genotypes.keepSB),
                "TandemRepeat" => Some(&mut genotypes.tandemRepeat),
                _ => None,
            };
            if let Some(field) = field {
                *field = true;
                continue;
            }
        }
        let info = match name {
            "BaseQualityRankSumTest" => BaseQualityRankSumTest,
            "ChromosomeCounts" => ChromosomeCounts,
            "Coverage" => Coverage,
            "DepthPerAlleleBySample" => {
                genotypes.alleleDepths = true;
                continue;
            }
            "DepthPerSampleHC" => {
                // GenotypeGVCFs and CombineGVCFs supply null read likelihoods.
                // DepthPerSampleHC.annotate then leaves the genotype unchanged.
                genotypes.sampleDepth = true;
                continue;
            }
            "ExcessHet" => ExcessHet,
            "FisherStrand" => FisherStrand,
            "InbreedingCoeff" => InbreedingCoeff,
            #[cfg(all(feature = "gkl-bgzf", not(feature = "htsjdk-jni")))]
            "IndelClassify" => IndelClassify,
            #[cfg(all(feature = "gkl-bgzf", not(feature = "htsjdk-jni")))]
            "IndelLength" => IndelLength,
            #[cfg(all(feature = "gkl-bgzf", not(feature = "htsjdk-jni")))]
            name if genotypes.flow.select(name) => continue,
            #[cfg(all(feature = "gkl-bgzf", not(feature = "htsjdk-jni")))]
            name if genotypes.extra.select(name) => continue,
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
    Ok((selected, genotypes))
}

/// Check the actual resolved annotations after exclusions. The return value
/// indicates that a caller needs the founder subset for genotype statistics.
#[cfg(all(feature = "gkl-bgzf", not(feature = "htsjdk-jni")))]
pub(crate) fn validateFounders(
    names: &[String], annotations: &[Info], genotypes: GenotypeAnnotations,
) -> HtsResult<bool> {
    if names.is_empty() { return Ok(false); }
    let stats = annotations.iter().any(|a| matches!(a, Info::ExcessHet | Info::InbreedingCoeff));
    if !genotypes.extra.validateFounderArguments() && !stats {
        return Err(Failure(1, concat!(
            "Pedigree argument \"pedigree\" or \"founder-id\" was specified without a pedigree annotation ",
            "being requested, (eg: InbreedingCoeff, ExcessHet, PossibleDeNovo, TransmittedSingleton))"
        ).into()));
    }
    Ok(stats)
}

/// The joint callers have no read groups supplying likelihoods. The first
/// unqualified order is used, falling back to the default at annotation time.
#[cfg(all(feature = "gkl-bgzf", not(feature = "htsjdk-jni")))]
pub(crate) fn establishFlowOrder<'a>(
    orders: &'a [String], annotations: &[Info], genotypes: GenotypeAnnotations,
) -> HtsResult<Option<&'a str>> {
    if !orders.is_empty() && !genotypes.flow.needsRef() &&
        !annotations.iter().any(|x| matches!(x, Info::IndelLength | Info::IndelClassify))
    {
        // FlowAnnotatorBase subclasses in GATKAnnotationPluginDescriptor
        // discovery order (the same order used by FlowAnnotatorBase.rs).
        let examples = [
            "HmerIndelLength", "HmerMotifs", "GcContent", "IndelLength",
            "VariantType", "IndelClassify", "HmerIndelNuc", "CycleSkipStatus",
        ];
        return Err(Failure(1, format!(
            "Flow argument \"flow-order-for-annotations\" was specified without a flow based annotation being requested, (eg: {}))",
            examples.join(", ")
        )));
    }
    // String.split(":") drops trailing empty components.
    Ok(orders.iter().map(|s| s.trim_end_matches(':'))
        .find(|s| !s.contains(':')))
}

fn getAnnotationsToKeep(args: &AnnotationArgs<&[String]>, resolved: &[&str]) -> HtsResult<Vec<String>> {
    use crate::gatk_vcf_constants::*;
    use ruhtsjdk::htsjdk::variant::vcf::VCFConstants;

    let mut keys = Vec::new();
    for name in args.getKeepSpecifiedCombinedAnnotationNames() {
        // Match getResolvedInstancesMap after exclusions. Delay the lookup
        // until traversal setup, even though plugin resolution ran earlier.
        if !resolved.contains(&name.as_str()) {
            return Err(Failure(2, format!(
                "Requested --keep-specific-combined-raw-annotation: {name} was not found in annotation list. Was it excluded with --annotations-to-exclude or not provided with --annotation?"
            )));
        }
        // VariantAnnotatorEngine asks each selected VariantAnnotation for
        // getKeyNames(), not its raw keys. Even a FORMAT annotation can
        // select an INFO value with the same name (for example AF or DP).
        let names: &[&str] = match name.as_str() {
            "AS_BaseQualityRankSumTest" => &[AS_BASE_QUAL_RANK_SUM_KEY],
            "AS_FisherStrand" => &[AS_FISHER_STRAND_KEY],
            "AS_InbreedingCoeff" => &[AS_INBREEDING_COEFFICIENT_KEY],
            "AS_MappingQualityRankSumTest" => &[AS_MAP_QUAL_RANK_SUM_KEY],
            "AS_QualByDepth" => &[AS_QUAL_BY_DEPTH_KEY],
            "AS_RMSMappingQuality" => &[AS_RMS_MAPPING_QUALITY_KEY],
            "AS_ReadPosRankSumTest" => &[AS_READ_POS_RANK_SUM_KEY],
            "AS_StrandBiasMutectAnnotation" => &[AS_SB_TABLE_KEY],
            "AS_StrandOddsRatio" => &[AS_STRAND_ODDS_RATIO_KEY],
            "AlleleFraction" => &[ALLELE_FRACTION_KEY],
            "AllelePseudoDepth" => &[PSEUDO_DEPTH_KEY, PSEUDO_FRACTION_KEY],
            "AssemblyComplexity" => &[
                HAPLOTYPE_EQUIVALENCE_COUNTS_KEY, HAPLOTYPE_COMPLEXITY_KEY, HAPLOTYPE_DOMINANCE_KEY,
            ],
            "BaseQuality" => &[MEDIAN_BASE_QUALITY_KEY],
            "BaseQualityHistogram" => &[BASE_QUAL_HISTOGRAM_KEY],
            "BaseQualityRankSumTest" => &[BASE_QUAL_RANK_SUM_KEY],
            "ChromosomeCounts" => crate::chromosome_counts_native::getKeyNames(),
            "ClippingRankSumTest" => &[CLIPPING_RANK_SUM_KEY],
            "CountNs" => &[N_COUNT_KEY],
            "Coverage" | "DepthPerSampleHC" => &[VCFConstants::DEPTH_KEY],
            "CycleSkipStatus" => &[FLOW_CYCLESKIP_STATUS],
            "DepthPerAlleleBySample" => &[VCFConstants::GENOTYPE_ALLELE_DEPTHS],
            "ExcessHet" => &[EXCESS_HET_KEY],
            "FisherStrand" => &[FISHER_STRAND_KEY],
            "FragmentDepthPerAlleleBySample" => &[FRAGMENT_ALLELE_DEPTHS],
            "FragmentLength" => &[MEDIAN_FRAGMENT_LENGTH_KEY],
            "GcContent" => &[FLOW_GC_CONTENT],
            "GenotypeSummaries" => &[NOCALL_CHROM_KEY, GQ_MEAN_KEY, GQ_STDEV_KEY],
            "HaplotypeFilteringAnnotation" => &[HAPLOTYPES_BEFORE_FILTERING_KEY, HAPLOTYPES_FILTERED_KEY],
            "HmerIndelLength" => &[FLOW_HMER_INDEL_LENGTH],
            "HmerIndelNuc" => &[FLOW_HMER_INDEL_NUC],
            "HmerMotifs" => &[FLOW_LEFT_MOTIF, FLOW_RIGHT_MOTIF],
            "InbreedingCoeff" => &[INBREEDING_COEFFICIENT_KEY],
            "IndelClassify" => &[FLOW_INDEL_CLASSIFY],
            "IndelLength" => &[FLOW_INDEL_LENGTH],
            "LikelihoodRankSumTest" => &[LIKELIHOOD_RANK_SUM_KEY],
            "MappingQuality" => &[MEDIAN_MAPPING_QUALITY_KEY],
            "MappingQualityRankSumTest" => &[MAP_QUAL_RANK_SUM_KEY],
            "MappingQualityZero" => &[VCFConstants::MAPPING_QUALITY_ZERO_KEY],
            "OrientationBiasReadCounts" => &[F1R2_KEY, F2R1_KEY],
            "OriginalAlignment" => &[ORIGINAL_CONTIG_MISMATCH_KEY],
            "PossibleDeNovo" => &[HI_CONF_DENOVO_KEY, LO_CONF_DENOVO_KEY],
            "QualByDepth" => &[QUAL_BY_DEPTH_KEY],
            "RMSMappingQuality" => &[VCFConstants::RMS_MAPPING_QUALITY_KEY, RAW_MAPPING_QUALITY_WITH_DEPTH_KEY],
            "RawGtCount" => &[RAW_GENOTYPE_COUNT_KEY],
            "ReadPosRankSumTest" => &[READ_POS_RANK_SUM_KEY],
            "ReadPosition" => &[MEDIAN_READ_POSITON_KEY],
            "ReferenceBases" => &[REFERENCE_BASES_KEY],
            "SampleList" => &[SAMPLE_LIST_KEY],
            "StrandBiasBySample" => &[STRAND_BIAS_BY_SAMPLE_KEY],
            "StrandOddsRatio" => &[STRAND_ODDS_RATIO_KEY],
            "TandemRepeat" => &[STR_PRESENT_KEY, REPEAT_UNIT_KEY, REPEATS_PER_ALLELE_KEY],
            "TransmittedSingleton" => &[TRANSMITTED_SINGLETON, NON_TRANSMITTED_SINGLETON],
            "UniqueAltReadCount" => &[AS_UNIQUE_ALT_READ_SET_COUNT_KEY],
            "VariantType" => &[FLOW_VARIANT_TYPE],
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

pub(crate) fn log10(x: f64) -> f64 {
    math::log10_with_reciprocal(x, reciprocalEstimate)
}

/// Overlaps are applied at the end of annotateContext, including for
/// hom-ref sites, before the caller cleans up the polymorphic genotypes.
struct GermlineAnnotations<'a, W: FnMut(&str)> {
    founders: Vec<String>,
    engine: VariantAnnotatorEngine<'a, W>,
    reference: &'a mut ReferenceContext,
    #[cfg(all(feature = "gkl-bgzf", not(feature = "htsjdk-jni")))]
    flow: crate::variant_annotator::flow_annotator_base::window::Selection,
    #[cfg(all(feature = "gkl-bgzf", not(feature = "htsjdk-jni")))]
    flowOrder: Option<&'a str>,
    #[cfg(all(feature = "gkl-bgzf", not(feature = "htsjdk-jni")))]
    tandemRepeat: bool,
    #[cfg(all(feature = "gkl-bgzf", not(feature = "htsjdk-jni")))]
    extra: crate::variant_annotator::no_likelihoods::NoLikelihoods,
    #[cfg(all(feature = "gkl-bgzf", not(feature = "htsjdk-jni")))]
    locus: (i32, i32),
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
        #[cfg(all(feature = "gkl-bgzf", not(feature = "htsjdk-jni")))]
        let vc = if homRef { vc } else { self.extra.annotateGenotypes(vc)? };
        let annotated = self.engine.annotateContextWithFounders(vc, homRef, &self.founders)?;
        #[cfg(all(feature = "gkl-bgzf", not(feature = "htsjdk-jni")))]
        let annotated = if homRef {
            annotated
        } else {
            self.extra.addInfoAnnotations(annotated, self.reference, self.locus)?
        };
        #[cfg(all(feature = "gkl-bgzf", not(feature = "htsjdk-jni")))]
        let annotated = if !homRef && self.tandemRepeat {
            tandem_repeat::annotate(self.reference, self.locus, annotated)?
        } else {
            annotated
        };
        #[cfg(all(feature = "gkl-bgzf", not(feature = "htsjdk-jni")))]
        let annotated = if !homRef && self.flow.needsRef() {
            self.flow.annotate(self.reference, self.locus, annotated, self.flowOrder)?
        } else {
            annotated
        };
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
    outputHeader: &'a VCFHeader,
    #[cfg(all(feature = "jvm-free", not(feature = "htsjdk-jni")))]
    somatic: Option<crate::genotype_gvcfs_regenotype_native::SomaticThresholds>,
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
        byLocus: Option<&VariantContext>,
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
        // setWindow(10, 10) is relative to the input interval, even if
        // regenotyping trims the reference or alternate alleles.
        #[cfg(all(feature = "gkl-bgzf", not(feature = "htsjdk-jni")))]
        { self.annotationEngine.locus = (loc.start, loc.end); }
        let mut germline = |vc| self.gvcfEngine.regenotypeVC(
            vc, force, self.outputHeader, &mut self.annotationEngine, warn,
        );
        #[cfg(all(feature = "jvm-free", not(feature = "htsjdk-jni")))]
        let result = if let Some(thresholds) = self.somatic {
            self.gvcfEngine.regenotypeSomaticVC(merged, force, self.outputHeader, thresholds)
        } else {
            germline(merged)
        };
        #[cfg(not(all(feature = "jvm-free", not(feature = "htsjdk-jni"))))]
        let result = germline(merged);
        if let Some(vc) = result? {
            if force || !isSpanningDeletionOnly(&vc) {
                self.writer.add(vc).map_err(|err| {
                    // VariantLocusWalker.traverse wraps IllegalStateException
                    // with the original driving record, not the merged call.
                    use ruhtsjdk::htsjdk::variant::vcf::VCFEncoderError;
                    let Some(cause) = err.get_ref()
                        .and_then(|e| e.downcast_ref::<VCFEncoderError>())
                        .filter(|e| e.className() == "java.lang.IllegalStateException")
                    else { return error(err); };
                    let Some(source) = byLocus.or_else(|| variants.first()) else {
                        return error(err);
                    };
                    let what = if byLocus.is_some() { "first variant start " } else { "" };
                    error(format!(
                        "org.broadinstitute.hellbender.exceptions.GATKException: Exception thrown at {what}{}:{} {}\nCaused by: {}: {}",
                        source.getContig(), source.getStart(), source, cause.className(), cause,
                    ))
                })?;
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
        let first = variants.first();
        let variants = getVariantSubsetToProcess(loc.start, variants, self.includeNonVariants)?;
        let base = self.annotationEngine
            .reference
            .getBaseForInterval(loc.contig, loc.start, loc.end)?;
        self.callRegion(loc, variants, first, base, force, warn)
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
            let base = self.annotationEngine
                .reference
                .getBaseForInterval(loc.contig, loc.start, loc.end)?;
            let Some(vc) = variant else { return Ok(()) };
            #[cfg(all(feature = "jvm-free", not(feature = "htsjdk-jni")))]
            if self.somatic.is_some() {
                return self.callRegion(loc, std::slice::from_ref(&vc), None, base, false, warn);
            }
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
            self.callRegion(loc, std::slice::from_ref(&vc), None, base, false, warn)
        })
    }
}

pub fn run(args: &JointArguments) -> HtsResult<()> {
    AnnotationArgs::validateMutex(&args.parsed)?;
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

/// FeatureManager registers GenotypeCalculationArgumentCollection.supportVariants
/// before dbSNP and the driving variants. GenotypeGVCFsEngine does not query
/// its records (HaplotypeCallerEngine does), but its dictionary participates
/// in GATKTool validation. The registration can release its reader after that
/// header is captured.
#[cfg(feature = "gkl-bgzf")]
fn populationDictionary<'a>(
    args: &JointArguments,
    dbOptions: impl FnOnce() -> HtsResult<GenomicsDBOptions<'a>>,
    temp: Option<&Path>,
) -> HtsResult<Option<Vec<(String, i32)>>> {
    use crate::{feature_data_source_native::variant_track::FeatureDataSource, variant_walker::native::user};
    use ruhtsjdk::htsjdk::variant::vcf::VCFReader;
    let name = "population-callset";
    let tag = args.tags(name).first().and_then(Option::as_deref);
    let Some(raw) = args.parsed.get(name).filter(|s| tag.is_some() || *s != "null") else {
        return Ok(None);
    };
    let dictionary = if let Some(workspace) = raw.strip_prefix("gendb://") {
        if workspace.is_empty() || workspace.contains("://") {
            return Err(unsupported("non-local population-callset workspace"));
        }
        let workspace = Path::new(workspace);
        if temp.is_some() && workspace.exists() {
            crate::genomicsdb_import_native_cli::check_genomicsdb_tmp(temp)?;
        }
        let db = dbOptions()?;
        let reader = VariantLocusWalker::initializeDrivingVariants(workspace, db)?;
        let header = reader.getHeaderForVariants();
        reader.close()?;
        let header = header?;
        if !args.perform_sequence_dictionary_validation() {
            return Ok(None);
        }
        header.getSequenceDictionary().map_err(user)?
    } else {
        if raw.contains("://") && !raw.starts_with("file://") {
            return Err(unsupported("non-local population-callset"));
        }
        let mut source = FeatureDataSource::new(raw, tag)?;
        let dictionary = if args.perform_sequence_dictionary_validation() {
            source.getSequenceDictionary()
        } else {
            Ok(None)
        };
        source.reader.close().map_err(user)?;
        dictionary?
    };
    dictionary.as_ref().map(gatk_tool_native::sequences).transpose()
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
    #[cfg(feature = "gkl-bgzf")]
    let shardSize = crate::sharding_vcf_writer_native::maxVariantsPerShard(
        args.parsed.get("max-variants-per-shard"),
    )?;
    #[cfg(not(feature = "gkl-bgzf"))]
    let shardSize = 0;
    let uri;
    let pathOut = if output.starts_with("file:") {
        use ruhtsjdk::htsjdk::io::{HtsPath, IOPath};
        uri = HtsPath::new(output).map_err(error)?;
        uri.toPath().map_err(error)?
    } else if output.contains("://") {
        return Err(unsupported("remote outputs"));
    } else {
        Path::new(output)
    };
    #[cfg(not(feature = "gkl-bgzf"))]
    if !pathOut.to_string_lossy().ends_with(".vcf") {
        return Err(unsupported("the requested variant output format or path"));
    }
    let enabled = |name: &str| args.get(name) == Some("true");
    let somaticInput = enabled("input-is-somatic");
    #[cfg(all(feature = "jvm-free", not(feature = "htsjdk-jni")))]
    let somatic = somaticInput.then_some(crate::genotype_gvcfs_regenotype_native::SomaticThresholds {
        tlodThreshold: number(args, "tumor-lod-to-emit", 3.5)?,
        sqThreshold: number(args, "somatic-quality-threshold", 3.0)?,
        afTolerance: number(args, "allele-fraction-error", 0.001)?,
    });
    let selection = AnnotationArgs::fromParsed(&args.parsed);
    crate::gatk_annotation_plugin_native::validateJointArguments(&args.parsed, &selection)?;
    let keepSpecific = !selection.getKeepSpecifiedCombinedAnnotationNames().is_empty();
    let mut resolved = Vec::new();
    let (annotations, genotypes) = makeVariantAnnotations(
        &selection,
        |name| {
            if keepSpecific {
                resolved.push(name);
            }
        },
        |name| unsupported(name),
    )?;
    #[cfg(all(feature = "gkl-bgzf", not(feature = "htsjdk-jni")))]
    let founders = if validateFounders(args.values("founder-id"), &annotations, genotypes)? {
        crate::pedigree_annotation_native::PedigreeAnnotation::orderedFounderIds(args.values("founder-id"))?
    } else {
        Vec::new()
    };
    #[cfg(not(feature = "gkl-bgzf"))]
    let founders = Vec::new();
    #[cfg(all(feature = "gkl-bgzf", not(feature = "htsjdk-jni")))]
    let flowOrder = establishFlowOrder(
        args.values("flow-order-for-annotations"), &annotations, genotypes,
    )?;
    let alleleSpecific = genotypes.asStrandBias || annotations.iter().any(|a| a.isAlleleSpecific());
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
    let (inputs, master) = gatk_tool_native::open_input_headers_with(args, |path| {
        let reference = ReferenceContext::new(path)?;
        let dict = sequences(reference.getSequenceDictionary()?)?;
        opened = Some((path.to_owned(), reference));
        Ok(dict)
    })?;
    let (path, mut reference) = opened.ok_or_else(|| error("Missing reference"))?;
    // Both feature initialization and the driving workspace use the same
    // lazy GenotypeGVCFs export settings. Local VCFs need no export.
    let mut cached = None;
    let mut dbArgs = GenomicsDBArgumentCollection {
        maxDiploidAltAllelesThatCanBeGenotyped: options.max_genomicsdb_alternate_alleles,
        useBCFCodec: options.use_bcf_codec,
        ..Default::default()
    };
    let mut dbOptions = || {
        let name = path.to_str().ok_or_else(|| error("Invalid reference path"))?;
        crate::genotype_gvcfs::getGenomicsDBOptions(
            &mut cached, Some(name), &mut dbArgs, options.max_alternate_alleles,
            options.max_genotype_count,
        ).copied()
    };
    #[cfg(feature = "gkl-bgzf")]
    let population = populationDictionary(args, &mut dbOptions, temp)?;
    #[cfg(not(feature = "gkl-bgzf"))]
    let population: Option<Vec<(String, i32)>> = None;
    #[cfg(feature = "gkl-bgzf")]
    let dbsnp = crate::joint_arguments::dbsnp_argument_collection::DbsnpArgumentCollection::new(&args.parsed)?;
    let walker = if let Some(workspace) = workspace {
        if temp.is_some() && Path::new(workspace).exists() {
            crate::genomicsdb_import_native_cli::check_genomicsdb_tmp(temp)?;
        }
        let db = dbOptions()?;
        VariantLocusWalker::initializeDrivingVariants(Path::new(workspace), db)?
    } else {
        // A plain VCF needs an index for a non-empty traversal restriction.
        // Resolve -L and -XL before deciding whether that restriction exists.
        VariantLocusWalker::initializeLocalDrivingVariants(inputName, false)?
    };
    let input = walker.headerForTraversal()?;
    let dictionary = walker.getSequenceDictionaryForDrivingVariants(&input)?;
    // VariantWalkerBase prefers the driving dictionary unless all lengths
    // are unknown. GenotypeGVCFs requires a reference, so the fallback is
    // always the explicit master or the reference, in that order.
    let useDriving = dictionary.as_ref().is_some_and(|dict| dict.getSequences().iter().any(
        |record| record.getSequenceLength() != ruhtsjdk::htsjdk::samtools::SAMSequenceRecord::UNKNOWN_SEQUENCE_LENGTH
    ));
    let specified = args.has("intervals") || args.has("exclude-intervals");
    let mut intervals = if specified {
        let selected = if useDriving { dictionary.as_ref() } else { master.as_ref() };
        let selected = match selected {
            Some(dict) => dict,
            None => reference.getSequenceDictionary()?,
        };
        args.traversal_intervals(selected, false)?
    } else {
        Vec::new()
    };
    if args.perform_sequence_dictionary_validation() {
        let driving = dictionary.as_ref().map(sequences).transpose()?;
        #[cfg(feature = "gkl-bgzf")]
        let dbsnp_dictionary = dbsnp.getSequenceDictionary()?;
        #[cfg(not(feature = "gkl-bgzf"))]
        let dbsnp_dictionary: Option<Vec<(String, i32)>> = None;
        let features: Vec<_> = population.as_deref().into_iter()
            .chain(dbsnp_dictionary.as_deref()).chain(driving.as_deref()).collect();
        inputs.validate_sequence_dictionaries(driving.as_deref(), &features)?;
    }
    drop(population);
    if !specified && mode != Mode::Anywhere {
        return Err(Failure(1, "Argument -L or -XL was missing: Intervals are required if --variant-output-filtering was specified or if the tool uses interval filtering.".into()));
    }
    walker.setIntervalsForTraversal(&intervals)?;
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
    let spans = crate::genotype_gvcfs::traversal::transformTraversalIntervals(
        &intervals, specified && options.merge_input_intervals,
    )?;
    let (dictionary, forced) = crate::genotype_gvcfs::traversal::initializeForceOutputIntervals(
        dictionary, args.values(crate::genotype_gvcfs::FORCE_OUTPUT_INTERVALS_NAME),
        options.include_non_variant_sites,
    )?;
    let force_present = forced.is_some();
    let forceOutputIntervals = forced.as_deref().map(detector).transpose()?;
    if !specified && (options.include_non_variant_sites || force_present) {
        // GATKTool.getTraversalIntervals covers the entire reference in
        // reference order, even for a subset or differently ordered input.
        #[cfg(not(feature = "htsjdk-jni"))]
        {
            intervals = crate::genome_loc_sorted_set_native::createSetFromSequenceDictionary(
                reference.getSequenceDictionary()?,
            )?;
        }
        #[cfg(feature = "htsjdk-jni")]
        for (name, length) in inputs.reference.as_deref().ok_or_else(|| error("Missing reference"))? {
            intervals.push(SimpleInterval::new(Some(name), 1, *length).map_err(error)?);
        }
    }
    drop(inputs);
    let metadata = command_line::get_default_tool_vcf_header_lines(args, options)?;
    let combined = options.keep_combined_raw_annotations;
    let rawAnnotationsToKeep = getAnnotationsToKeep(&selection, &resolved)?;
    #[cfg(feature = "gkl-bgzf")]
    let overlaps = dbsnp.dbsnp.map(|source| {
        crate::variant_annotator::VariantOverlapAnnotator::new(&args.parsed, vec![source])
    }).transpose()?;
    let header = setupVCFWriterWithDbsnp(
        &input, &annotations, combined, genotypes, annotateDiscovered, metadata, args.get("dbsnp").is_some(),
    )?;
    let mut builder = VariantContextWriterBuilder::new();
    builder.clearOptions();
    if shardSize == 0 {
        use ruhtsjdk::htsjdk::variant::variantcontext::writer::OutputType;
        builder.setOutputPath(pathOut).map_err(writer_error)?;
        // GATKVariantContextUtils.createVCFWriter lets HTSJDK select BCF
        // and block compression. Unrecognized suffixes default to text VCF.
        // The two common suffixes already determine the type unambiguously.
        if !output.ends_with(".vcf.gz") && !output.ends_with(".vcf") {
            match VariantContextWriterBuilder::determineOutputTypeFromFile(pathOut).map_err(writer_error)? {
                OutputType::UNSPECIFIED => {
                    if !matches!(args.verbosity, "ERROR" | "OFF") {
                        let suffix = pathOut.file_name().and_then(|n| n.to_str())
                            .and_then(|n| n.rsplit_once('.')).map_or("", |(_, ext)| ext);
                        eprintln!("WARN  GATKVariantContextUtils - Can't determine output variant file format from output file extension \"{suffix}\". Defaulting to VCF.");
                    }
                    builder.setOutputFileType(OutputType::VCF).map_err(writer_error)?;
                }
                OutputType::VCF_STREAM | OutputType::BCF_STREAM => return Err(unsupported("output streams")),
                _ => {}
            }
        }
    }
    let selected = if useDriving {
        drop(master);
        Some(dictionary)
    } else {
        drop(dictionary);
        master
    };
    if args.get("create-output-variant-index") != Some("false") {
        let dict = match selected {
            Some(dict) => dict,
            None => reference.getSequenceDictionary()?.clone(),
        };
        builder
            .setReferenceDictionary(Some(dict))
            .setOption(Options::INDEX_ON_THE_FLY);
    } else {
        drop(selected);
    }
    if enabled("lenient") {
        builder.setOption(Options::ALLOW_MISSING_FIELDS_IN_HEADER);
    }
    if enabled("sites-only-vcf-output") {
        builder.setOption(Options::DO_NOT_WRITE_GENOTYPES);
    }
    builder.setCreateMD5(enabled("create-output-variant-md5"));
    #[cfg(feature = "gkl-bgzf")]
    let mut unfiltered = crate::sharding_vcf_writer_native::build(
        builder, pathOut, shardSize,
    ).map_err(writer_error)?;
    #[cfg(not(feature = "gkl-bgzf"))]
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
    if somaticInput {
        warn("Note that the Mutect2 reference confidence mode is in BETA -- the likelihoods model and output format are subject to change in subsequent versions.");
    }
    let mut traversal = Traversal {
        outputHeader: &header,
        #[cfg(all(feature = "jvm-free", not(feature = "htsjdk-jni")))]
        somatic,
        merger: ReferenceConfidenceVariantContextMerger::new(&input, &annotations)
            .withSomaticMerge(somaticInput, false),
        annotationEngine: GermlineAnnotations {
            founders,
            reference: &mut reference,
            #[cfg(all(feature = "gkl-bgzf", not(feature = "htsjdk-jni")))]
            flow: genotypes.flow,
            #[cfg(all(feature = "gkl-bgzf", not(feature = "htsjdk-jni")))]
            flowOrder,
            #[cfg(all(feature = "gkl-bgzf", not(feature = "htsjdk-jni")))]
            tandemRepeat: genotypes.tandemRepeat,
            #[cfg(all(feature = "gkl-bgzf", not(feature = "htsjdk-jni")))]
            extra: crate::variant_annotator::no_likelihoods::NoLikelihoods::new(genotypes.extra),
            #[cfg(all(feature = "gkl-bgzf", not(feature = "htsjdk-jni")))]
            locus: (0, 0),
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
            genotypes.keepSB,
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
    let close = writer.close().map_err(|err| {
        #[cfg(feature = "gkl-bgzf")]
        if shardSize == 0 {
            return writer_error(crate::sharding_vcf_writer_native::ShardingVCFWriter::fileError(
                err, pathOut.display().to_string(), true,
            ));
        }
        writer_error(err)
    });
    let close_reference = reference.close();
    status.and(close).and(close_reference).and(walker.close())
}

pub(crate) fn genotypingMath() -> Log10Math {
    Log10Math {
        exp: math::exp_f64, log10, factorialLog: commons_math::combinatorics::factorial_log,
        pow10: rupicard_core::picard::fingerprint::haplotype_probabilities_using_log_likelihoods::probability_pow10,
    }
}
