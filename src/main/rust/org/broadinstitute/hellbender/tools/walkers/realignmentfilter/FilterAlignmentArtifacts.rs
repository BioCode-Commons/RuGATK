//! Human somatic variant filtering with default Mutect2 assembly parameters.
//! The grouped walker supplies filtered variants and indexed reads.
#![allow(non_snake_case)]

use crate::{
    allele_likelihoods_native::{changeEvidenceRecords, switchToNaturalLog},
    assembly_based_caller_argument_collection::AssemblyBasedCallerArgumentCollection,
    assembly_based_caller_utils_native::{
        assembleReads, forEachCoveredPileup, realignRecordsToTheirBestHaplotypeWithAligner,
        splitRecordsBySample, AssemblyRegionReads, ReferenceEvidence,
    },
    base_vertex::GraphContext,
    haplotype_bam_writer_native::{HaplotypeBAMWriter, WriterType},
    indexed_sample_list::IndexedSampleList,
    mutect_read_threading_assembler_argument_collection::MutectReadThreadingAssemblerArgumentCollection,
    pairhmm_likelihood_calculation_engine::{PCRErrorModel, ReadLikelihoodOptions},
    pairhmm_likelihood_calculation_engine_native::PairHMMLikelihoodCalculationEngine,
    pairhmm_native_argument_collection::PairHMMNativeArgumentCollection,
    read_threading_assembler_native::{LocalAssembly, ReadThreadingAssembler},
    reference_context_native::ReferenceContext,
    sam_file_destination_native::SAMFileDestination,
    sample_list::SampleName,
    assembly_region::{AssemblyRegion, AssemblyRegionWithReads},
    apply_bqsr_unique_arguments::integer,
    indexed_bam_source::{read_filtering_iterator_native::ReadFilteringIterator, IndexedBam},
    interval_filtering_vcf_writer_native::{IntervalFilteringVcfWriter, Mode},
    multi_variant_walker_grouped_by_overlap::StartIntervals,
    multi_variant_walker_grouped_on_start::Grouping,
    multi_variant_walker_native::{MultiVariantWalker, ReadTraversal},
    base_utils::baseIndexToSimpleBase,
    bwa_mem_alignment::BwaMemAlignment,
    clipping_op_native::elements,
    failure::{Failure, HtsResult},
    gatk_data_source::GATKDataSource,
    gatk_vcf_constants::{
        ALIGNMENT_ARTIFACT_FILTER_NAME, ALIGNMENT_SCORE_DIFFERENCE_KEY, JOINT_ALIGNMENT_COUNT_KEY,
        UNITIG_SIZES_KEY,
    },
    gatk_vcf_header_lines_native::{getFilterLine, getInfoLine},
    math_utils::maxElementIndexInt,
    mutect2_engine_native::{makeStandardMutect2ReadFilters, readFilterDefaults},
    queryname_sam::sam_error,
    read_pileup::ReadPileup,
    read_walker_native::{
        library::read_group, read_filter::ReadFilter,
        sam::{resolveReadFiltersWithStringency, withReadLengthDefault, ReadToolOptions, ResolvedReadFilters},
        Predicate, ReadsPathDataSource,
    },
    reads_context::ReadsContext,
    realignment_argument_collection::RealignmentArgumentCollection,
    realignment_engine::RealignmentEngine,
    reference_confidence_model::native::ReferenceRead,
    simple_interval::SimpleInterval,
    smith_waterman::Implementation,
    variant_walker::native::user,
    variant_walker_base_native::{enabled, internal, writerError, VariantWalkerBase},
};
use ruhtsjdk::htsjdk::{
    io::{HtsPath, IOPath},
    samtools::{
        SAMFileHeader, SAMRecord,
        SAMSequenceDictionary, ValidationStringency,
    },
    variant::{
        variantcontext::{writer::VariantContextWriter, VariantAttribute, VariantContext, VariantContextBuilder},
        vcf::{VCFHeader, VCFMetadataLine},
    },
};
use rupicard_barclay::argparser::command_line_argument_parser::{
    ArgumentSpec as Spec, ParsedArguments,
};
use rupicard_jdk::java::{lang::j_str::JStr, util::hash_map::StringValueMap};
use std::{
    borrow::Cow,
    cmp::Reverse,
    path::Path,
    collections::{HashMap, HashSet},
    sync::Arc,
};

pub const DEFAULT_DISTANCE_TO_GROUP_VARIANTS: i32 = 1000;
pub const DEFAULT_REF_PADDING: i32 = 100;
pub const DEFAULT_MAX_GROUPED_SPAN: i32 = 10_000;
pub const DEFAULT_INDEL_START_TOLERANCE: i32 = 5;
pub const DEFAULT_KMER_SIZE: i32 = 21;
pub const INDEL_START_TOLERANCE_LONG_NAME: &str = "indel-start-tolerance";
pub const KMER_SIZE_LONG_NAME: &str = "kmer-size";
pub const DONT_SKIP_ALREADY_FILTERED_VARIANTS_LONG_NAME: &str = "dont-skip-filtered-variants";
const MIN_UNITIG_LENGTH: usize = 30;
const ASSEMBLY_PADDING: i32 = 50;

pub fn getDefaultReadFilters() -> &'static [&'static str] {
    makeStandardMutect2ReadFilters()
}

pub fn makeVariantFilter(dontSkipFilteredVariants: bool) -> impl Fn(&VariantContext) -> bool {
    move |vc| dontSkipFilteredVariants || !vc.isFiltered()
}

pub fn requiresReads() -> bool { true }
pub fn defaultDistanceToGroupVariants() -> i32 { DEFAULT_DISTANCE_TO_GROUP_VARIANTS }
pub fn defaultReferenceWindowPadding() -> i32 { DEFAULT_REF_PADDING }
pub fn defaultMaxGroupedSpan() -> i32 { DEFAULT_MAX_GROUPED_SPAN }

pub fn outputHeader(
    inputHeader: &VCFHeader,
    defaultToolVCFHeaderLines: impl IntoIterator<Item = VCFMetadataLine>,
) -> HtsResult<VCFHeader> {
    let mut lines = inputHeader.getMetaDataInSortedOrder().map_err(internal)?;
    lines.push(getFilterLine(ALIGNMENT_ARTIFACT_FILTER_NAME)?.into());
    for key in [UNITIG_SIZES_KEY, ALIGNMENT_SCORE_DIFFERENCE_KEY, JOINT_ALIGNMENT_COUNT_KEY] {
        lines.push(getInfoLine(key)?.into());
    }
    lines.extend(defaultToolVCFHeaderLines);
    VCFHeader::fromMetaDataAndSamples(lines, inputHeader.getGenotypeSamples().to_vec())
        .map_err(internal)
}

pub struct VariantReadRegion {
    pub span: SimpleInterval,
    pub paddedSpan: SimpleInterval,
    pub reads: Vec<SAMRecord>,
}

/// Keep context order and multiplicity, including records present in more
/// than one overlapping context. The default Mutect2 read filters are
/// deterministic, so one decode serves the entire group of variants.
fn groupReads(readsContexts: &mut [ReadsContext<'_>]) -> HtsResult<Vec<SAMRecord>> {
    let mut reads = Vec::new();
    for context in readsContexts {
        for read in context.iterator()? {
            reads.push(read?);
        }
    }
    Ok(reads)
}

/// Physical records for one interval shared by consecutive identical VC
/// spans. Each span contributes a complete copy of the selected records,
/// in BAM order, including mates whose names match across intervals.
struct RepeatedSpan {
    start: usize,
    end: usize,
    extra: usize,
}

fn repeatSelected(
    mut records: impl Iterator<Item = Option<SAMRecord>>,
    repeated: &[RepeatedSpan],
) -> Vec<SAMRecord> {
    let mut selected = Vec::new();
    let mut next = 0;
    for span in repeated {
        selected.extend(records.by_ref().take(span.start - next).flatten());
        let first = selected.len();
        selected.extend(records.by_ref().take(span.end - span.start).flatten());
        let end = selected.len();
        if first != end {
            for _ in 0..span.extra {
                selected.extend_from_within(first..end);
            }
        }
        next = span.end;
    }
    selected.extend(records.flatten());
    selected
}

fn forEachVariantReadName<'a>(
    reads: &'a [SAMRecord],
    vc: &VariantContext,
    indelStartTolerance: i32,
    mut visit: impl FnMut(Option<&'a str>),
) -> HtsResult<()> {
    for read in reads {
        if RealignmentEngine::supportsVariant(read, vc, indelStartTolerance)? {
            visit(read.tryGetReadName().map_err(sam_error)?);
        }
    }
    Ok(())
}

// The Java stream applies its first variant's support predicate while
// traversing the filtered records. On a read failure, only the prefix already
// delivered by ReadFilteringIterator could have failed earlier. Reuse the
// retained records and skip allocating a name set on this error path.
#[cold]
fn readFailure(
    cause: Failure,
    delivered: &[SAMRecord],
    variants: &[VariantContext],
    indelStartTolerance: i32,
) -> Failure {
    if let Some(vc) = variants.first() {
        if let Err(earlier) = forEachVariantReadName(delivered, vc, indelStartTolerance, |_| {}) {
            return earlier;
        }
    }
    cause
}

/// A mate with the same name can support the selected region even if it
/// does not itself match the alternate allele. Only retained records need
/// independent mutable copies, and the final variant can take ownership.
pub fn makeAssemblyRegionFromVariantReads(
    reads: Cow<'_, [SAMRecord]>,
    vc: &VariantContext,
    bamHeader: Arc<SAMFileHeader>,
    indelStartTolerance: i32,
) -> HtsResult<VariantReadRegion> {
    makeRegion(reads, &[], vc, bamHeader, indelStartTolerance)
}

fn makeRegion(
    reads: Cow<'_, [SAMRecord]>,
    repeated: &[RepeatedSpan],
    vc: &VariantContext,
    bamHeader: Arc<SAMFileHeader>,
    indelStartTolerance: i32,
) -> HtsResult<VariantReadRegion> {
    let mut variantReadNames = HashSet::new();
    forEachVariantReadName(&reads, vc, indelStartTolerance, |name| {
        variantReadNames.insert(name);
    })?;
    let mut variantReads = if repeated.is_empty() && matches!(&reads, Cow::Borrowed(_)) {
        // The shared group remains available to later variants. Select the
        // retained mates directly without allocating a mask for every site.
        let mut selected = Vec::new();
        for read in reads.iter() {
            let name = read.tryGetReadName().map_err(sam_error)?;
            if variantReadNames.contains(&name) {
                selected.push(read.clone());
            }
        }
        selected
    } else {
        // The name set borrows the originals. Release those borrows before
        // moving the last variant's records into its assembly.
        let mut retained = Vec::with_capacity(reads.len());
        for read in reads.iter() {
            let name = read.tryGetReadName().map_err(sam_error)?;
            retained.push(variantReadNames.contains(&name));
        }
        drop(variantReadNames);
        match reads {
            Cow::Owned(mut records) if repeated.is_empty() => {
                let mut flags = retained.into_iter();
                records.retain(|_| flags.next().unwrap_or(false));
                records
            }
            Cow::Owned(records) => repeatSelected(
                records.into_iter().zip(retained).map(|(record, keep)| keep.then_some(record)), repeated,
            ),
            Cow::Borrowed(records) => repeatSelected(
                records.iter().zip(retained).map(|(record, keep)| keep.then(|| record.clone())), repeated,
            ),
        }
    };
    variantReads.sort_by_key(SAMRecord::getAlignmentStart);
    let firstReadStart = variantReads.first().map_or(vc.getStart(), SAMRecord::getAlignmentStart);
    let mut lastReadEnd = None;
    for read in &variantReads {
        let end = read.getAlignmentEnd().map_err(sam_error)?;
        lastReadEnd = Some(lastReadEnd.map_or(end, |old: i32| old.max(end)));
    }
    let assemblyWindow = SimpleInterval::new(
        Some(vc.getContig()),
        firstReadStart.wrapping_sub(ASSEMBLY_PADDING).max(1),
        lastReadEnd.unwrap_or(vc.getEnd()).wrapping_add(ASSEMBLY_PADDING),
    ).map_err(internal)?;
    let region = AssemblyRegion::newWithContexts(assemblyWindow, true, 0, bamHeader)?;
    let mut assemblyRegion = AssemblyRegionWithReads::new(region);
    assemblyRegion.addAll(variantReads.iter().map(Ok))?;
    Ok(VariantReadRegion {
        span: assemblyRegion.getSpan().clone(),
        paddedSpan: assemblyRegion.getPaddedSpan().clone(),
        reads: variantReads,
    })
}

struct InsertionCount<'s> {
    count: usize,
    firstSample: &'s str,
    firstElement: usize,
}

fn consensusInsertion<'a>(
    counts: &'a HashMap<String, InsertionCount<'_>>,
    max: usize,
) -> HtsResult<&'a str> {
    let mut winners = counts.iter().filter(|(_, entry)| entry.count == max);
    let (first, _) = winners.next().ok_or_else(|| internal("Missing insertion vote"))?;
    if winners.next().is_none() {
        return Ok(first);
    }

    // Guava 32.1.3 HashMultiset.create() uses a default Java HashMap.
    // copyHighestCountFirst sorts its entrySet stably. All distinct keys,
    // even non-winners, affect table growth and hence the first tied key.
    let mut distinct = counts.iter().collect::<Vec<_>>();
    distinct.sort_unstable_by(|(_, a), (_, b)| {
        a.firstSample.encode_utf16().cmp(b.firstSample.encode_utf16())
            .then_with(|| a.firstElement.cmp(&b.firstElement))
    });
    let mut order = StringValueMap::default();
    for (bases, vote) in distinct {
        order.put(Some(JStr::from(bases.as_str())), (bases.as_str(), vote.count));
    }
    let winner = order.values().find_map(|&(bases, count)| (count == max).then_some(bases));
    winner.ok_or_else(|| internal("Missing consensus insertion"))
}

/// Reuse the no-downsampling, deletion-inclusive LIBS traversal. Only
/// contiguous nonempty loci extend the current consensus sequence.
pub fn getUnitigs(
    bamHeader: &SAMFileHeader,
    regionForGenotyping: &AssemblyRegionReads<'_>,
) -> HtsResult<Vec<Vec<u8>>> {
    let reads = &regionForGenotyping.reads;
    if reads.is_empty() {
        return Ok(Vec::new());
    }
    // splitReadsBySample has already resolved the read groups for likelihoods.
    // With downsampling disabled LIBS uses all samples in a single pileup.
    let mut sampleNames = bamHeader.getReadGroups().iter().filter_map(|rg| rg.getSample());
    let Some(firstSample) = sampleNames.next() else {
        return Err(Failure(3, "java.lang.IllegalArgumentException: samples list must not be empty".into()));
    };
    let multipleSamples = sampleNames.any(|s| s != firstSample);
    let cigars = reads.iter().map(|r| r.getCigar().map(elements).map_err(sam_error))
        .collect::<HtsResult<Vec<_>>>()?;
    let mut evidence = Vec::with_capacity(reads.len());
    for (record, cigar) in reads.iter().zip(&cigars) {
        let read = ReferenceRead::new(
            record.tryGetReadBases().map_err(sam_error)?.unwrap_or_default(),
            record.getBaseQualities().unwrap_or_default(),
            cigar,
        );
        evidence.push(ReferenceEvidence::new(record, read)?);
    }
    let contig = regionForGenotyping.paddedSpan.getContig();
    let mut unitigs = Vec::new();
    let mut current = Vec::new();
    let mut lastCoveredLocus = i32::MIN;
    let mut insertions = HashMap::<String, InsertionCount<'_>>::new();
    forEachCoveredPileup(contig, &evidence, |locus, column| {
        if locus != lastCoveredLocus.wrapping_add(1) {
            if current.len() > MIN_UNITIG_LENGTH {
                unitigs.push(std::mem::take(&mut current));
            } else {
                current.clear();
            }
        }
        lastCoveredLocus = locus;
        let counts = ReadPileup::new(column).getBaseCounts().map_err(internal)?;
        let deletions = column.iter().filter(|pe| pe.isDeletion()).count();
        // Integer division is deliberate, including the depth-one case.
        if deletions >= column.len() / 2 {
            return Ok(());
        }
        current.push(baseIndexToSimpleBase(maxElementIndexInt(&counts) as i32));
        insertions.clear();
        let mut count = 0;
        let mut max = 0;
        let mut records = evidence.iter().zip(reads);
        for (index, pe) in column.iter().enumerate() {
            if let Some(bases) = pe.getBasesOfImmediatelyFollowingInsertion().map_err(internal)? {
                // LIBS visits samples in TreeSet order and keeps the read
                // order within each sample. The streamed column preserves
                // the relative order of the active reads, so use a forward
                // cursor to recover the sample only at insertion positions.
                let sample = if multipleSamples {
                    let (_, record) = records.find(|(e, _)| std::ptr::eq(&e.read, pe.getRead()))
                        .ok_or_else(|| internal("Missing active insertion read"))?;
                    bamHeader.getReadGroup(read_group(record)?)
                        .and_then(|rg| rg.getSample())
                        .ok_or_else(|| internal("Missing sample for active insertion read"))?
                } else {
                    firstSample
                };
                let vote = insertions.entry(bases).or_insert(InsertionCount {
                    count: 0,
                    firstSample: sample,
                    firstElement: index,
                });
                if multipleSamples && sample.encode_utf16().cmp(vote.firstSample.encode_utf16()).is_lt() {
                    vote.firstSample = sample;
                    vote.firstElement = index;
                }
                vote.count += 1;
                max = max.max(vote.count);
                count += 1;
            }
        }
        if count > column.len() / 2 {
            current.extend_from_slice(consensusInsertion(&insertions, max)?.as_bytes());
        }
        Ok(())
    })?;
    if current.len() > MIN_UNITIG_LENGTH {
        unitigs.push(current);
    }
    Ok(unitigs)
}

fn jointAlignmentScore(alignments: &[BwaMemAlignment<'_>]) -> i32 {
    alignments.iter().fold(0i32, |sum, a| sum.wrapping_add(a.alignerScore))
}

fn totalMismatches(alignments: &[BwaMemAlignment<'_>]) -> i32 {
    alignments.iter().fold(0i32, |sum, a| sum.wrapping_add(a.nMismatches))
}

/// The final part of apply reads the finalized assembly region. Changes to
/// the likelihood evidence for optional BAM output do not replace its reads.
pub fn applyToRegionForGenotyping(
    vc: &VariantContext,
    bamHeader: &SAMFileHeader,
    regionForGenotyping: &AssemblyRegionReads<'_>,
    referenceDictionary: &SAMSequenceDictionary,
    engine: &RealignmentEngine,
    args: &RealignmentArgumentCollection,
) -> HtsResult<VariantContext> {
    let unitigs = getUnitigs(bamHeader, regionForGenotyping)?;
    let mut vcb = VariantContextBuilder::fromVariant(vc);
    let sizes = unitigs.iter().map(|u| u.len() as i32).collect::<Vec<_>>();
    let totalBases = sizes.iter().copied().fold(0i32, i32::wrapping_add);
    vcb.attribute(UNITIG_SIZES_KEY, VariantAttribute::Integers(sizes));
    let owned = unitigs.iter().map(|u| engine.realign(u)).collect::<HtsResult<Vec<_>>>()?;
    let mut views = owned.iter().map(|group| {
        group.iter().map(|a| a.asAlignment()).collect::<Vec<_>>()
    }).collect::<Vec<_>>();
    let joint = RealignmentEngine::findJointAlignments(
        &mut views, args.maxReasonableFragmentLength,
    )?;
    vcb.attribute(JOINT_ALIGNMENT_COUNT_KEY, joint.len() as i32);

    // Java's stable sort breaks ties in HashSet iteration order. Check
    // every tie that can affect FILTER or the presence of ALIGN_DIFF.
    let mut ranked: Vec<_> = joint.iter().map(|g| (jointAlignmentScore(g), g)).collect();
    ranked.sort_by_key(|&(score, _)| Reverse(score));
    if let Some(&(bestScore, best)) = ranked.first() {
        let refId = referenceDictionary.getSequenceIndex(vc.getContig());
        let offContig = best[0].refId != refId;
        for &(score, alternative) in &ranked[1..] {
            if score != bestScore { break; }
            if (alternative[0].refId != refId) != offContig {
                return Err(Failure(69, "Best joint alignments disagree on the variant contig".into()));
            }
        }
        if offContig {
            vcb.filter(ALIGNMENT_ARTIFACT_FILTER_NAME).map_err(internal)?;
        } else if let Some(&(secondScore, second)) = ranked.get(1) {
            let scoreDiff = bestScore.wrapping_sub(secondScore);
            vcb.attribute(ALIGNMENT_SCORE_DIFFERENCE_KEY, scoreDiff);
            if f64::from(scoreDiff) / f64::from(totalBases) < args.minAlignerScoreDifferencePerBase {
                let firstMismatches = totalMismatches(best);
                let secondMismatches = totalMismatches(second);
                let supportsFilter = |first: i32, next: i32| {
                    f64::from(next.wrapping_sub(first)) / f64::from(totalBases)
                        < args.minMismatchDifferencePerBase
                };
                let multimapping = supportsFilter(firstMismatches, secondMismatches);
                if bestScore == secondScore {
                    // Either ordering of any two distinct top-scoring groups
                    // is possible. Mismatch counts are nonnegative on normal
                    // BWA output, so the two extrema suffice in that case.
                    let mut min = firstMismatches.min(secondMismatches);
                    let mut max = firstMismatches.max(secondMismatches);
                    for &(score, group) in &ranked[2..] {
                        if score != bestScore { break; }
                        let n = totalMismatches(group);
                        min = min.min(n);
                        max = max.max(n);
                    }
                    if max.checked_sub(min).is_none() || supportsFilter(min, max) != supportsFilter(max, min) {
                        return Err(Failure(69, "Joint alignment tie can change the mismatch filter".into()));
                    }
                } else {
                    for &(score, group) in &ranked[2..] {
                        if score != secondScore { break; }
                        if supportsFilter(firstMismatches, totalMismatches(group)) != multimapping {
                            return Err(Failure(69, "Second joint alignment tie can change the mismatch filter".into()));
                        }
                    }
                }
                if multimapping {
                    vcb.filter(ALIGNMENT_ARTIFACT_FILTER_NAME).map_err(internal)?;
                }
            }
        }
    }
    vcb.makeOwned().map_err(internal)
}

pub struct FilterAlignmentArtifacts<W> {
    bamHeader: Arc<SAMFileHeader>,
    samplesList: IndexedSampleList,
    referenceReader: ReferenceContext,
    vcfWriter: W,
    haplotypeBAMWriter: Option<HaplotypeBAMWriter<SAMFileDestination>>,
    caller: AssemblyBasedCallerArgumentCollection,
    assemblyEngine: ReadThreadingAssembler,
    graph: GraphContext,
    likelihoodCalculationEngine: PairHMMLikelihoodCalculationEngine,
    realignmentEngine: RealignmentEngine,
    realignmentArgumentCollection: RealignmentArgumentCollection,
    indelStartTolerance: i32,
}

impl<W: VariantContextWriter> FilterAlignmentArtifacts<W> {
    /// The caller supplies the output writer factory and GATK-generated
    /// SAM header so that initialization and header side effects stay ordered.
    #[allow(clippy::too_many_arguments)]
    pub fn onTraversalStart(
        bamHeader: Arc<SAMFileHeader>,
        inputHeader: &VCFHeader,
        referencePath: &Path,
        realignmentArgumentCollection: RealignmentArgumentCollection,
        indelStartTolerance: i32,
        createVCFWriter: impl FnOnce() -> HtsResult<W>,
        defaultToolVCFHeaderLines: impl IntoIterator<Item = VCFMetadataLine>,
        bamOutput: Option<(&Path, &SAMFileHeader)>,
    ) -> HtsResult<Self> {
        {
            Self::onTraversalStartWithAligner(
                bamHeader, inputHeader, Some(referencePath), realignmentArgumentCollection,
                indelStartTolerance, createVCFWriter,
                || Ok(defaultToolVCFHeaderLines), |_| makeBamWriter(bamOutput),
                Implementation::default(),
            )
        }
    }

    #[allow(clippy::too_many_arguments)]
    fn onTraversalStartWithAligner<L: IntoIterator<Item = VCFMetadataLine>>(
        bamHeader: Arc<SAMFileHeader>,
        inputHeader: &VCFHeader,
        referencePath: Option<&Path>,
        realignmentArgumentCollection: RealignmentArgumentCollection,
        indelStartTolerance: i32,
        createVCFWriter: impl FnOnce() -> HtsResult<W>,
        defaultToolVCFHeaderLines: impl FnOnce() -> HtsResult<L>,
        createBamWriter: impl FnOnce(&SAMFileHeader) -> HtsResult<Option<HaplotypeBAMWriter<SAMFileDestination>>>,
        smithWatermanImplementation: Implementation,
    ) -> HtsResult<Self> {
        // GATK selects the aligner before opening the BWA image or VCF.
        if !smithWatermanImplementation.supported() {
            return Err(Failure(2, Implementation::HARDWARE_ERROR.to_owned()));
        }
        let realignmentEngine = RealignmentEngine::new(&realignmentArgumentCollection)?;
        let mut vcfWriter = createVCFWriter()?;
        let initialized = (|| -> HtsResult<_> {
            let header = outputHeader(inputHeader, defaultToolVCFHeaderLines()?)?;
            vcfWriter.writeHeader(&header).map_err(writerError)?;
            // ReadUtils.getSamplesFromHeader uses a Java TreeSet<String>.
            let mut samples = bamHeader.getReadGroups().iter()
                .filter_map(|rg| rg.getSample())
                .map(|name| Some(SampleName::from(name.encode_utf16().collect::<Vec<_>>())))
                .collect::<Vec<_>>();
            samples.sort_unstable();
            samples.dedup();
            let samplesList = IndexedSampleList::fromCollection(Some(&samples))
                .map_err(|e| internal(format!("{e:?}")))?;
            // A cleared -R is accepted at startup. The tool calls Utils.nonNull
            // only after writing the VCF header and constructing the sample list.
            let referenceReader = ReferenceContext::new(referencePath.ok_or_else(||
                Failure(3, "java.lang.IllegalArgumentException: Null object is not allowed here.".into())
            )?)?;

            // The generic finalization and SW parameters are inherited from
            // AssemblyBasedCallerArgumentCollection. M2 supplies its own
            // read-threading assembler with adaptive pruning enabled.
            let caller = AssemblyBasedCallerArgumentCollection::default();
            let mut assemblyEngine = MutectReadThreadingAssemblerArgumentCollection::default()
                .makeReadThreadingAssembler(|message| eprintln!("{message}"))?;
            assemblyEngine.smithWatermanImplementation = smithWatermanImplementation;
            assemblyEngine.minBaseQualityToUseInAssembly = caller.minBaseQualityScore;
            let mut likelihoodCalculationEngine = PairHMMLikelihoodCalculationEngine::new(
                10, ReadLikelihoodOptions::default(), PCRErrorModel::CONSERVATIVE, 18, false, true,
            )?;
            // Both FASTEST_AVAILABLE vector choices require AVX in this
            // runtime. The base engine uses LOGLESS_CACHING on older CPUs.
            #[cfg(any(target_arch = "x86_64", target_arch = "x86"))]
            if std::is_x86_feature_detected!("avx") {
                likelihoodCalculationEngine = likelihoodCalculationEngine
                    .withNativeArguments(PairHMMNativeArgumentCollection::default(), true)?;
            }
            let haplotypeBAMWriter = createBamWriter(&bamHeader)?;
            Ok((samplesList, referenceReader, caller, assemblyEngine, likelihoodCalculationEngine, haplotypeBAMWriter))
        })();
        let (samplesList, referenceReader, caller, assemblyEngine, likelihoodCalculationEngine, haplotypeBAMWriter) =
            initialized.map_err(|error| {
                let _ = vcfWriter.close();
                error
            })?;
        Ok(Self {
            bamHeader, samplesList, referenceReader, vcfWriter, haplotypeBAMWriter,
            caller, assemblyEngine, graph: GraphContext::default(),
            likelihoodCalculationEngine, realignmentEngine,
            realignmentArgumentCollection, indelStartTolerance,
        })
    }

    pub fn apply(
        &mut self,
        variantContexts: &[VariantContext],
        _referenceContext: &ReferenceContext,
        readsContexts: &mut [ReadsContext<'_>],
    ) -> HtsResult<()> {
        if variantContexts.is_empty() {
            return Ok(());
        }
        self.applyToReads(variantContexts, groupReads(readsContexts)?, &[])
    }

    fn applyToReads(
        &mut self,
        variantContexts: &[VariantContext],
        mut reads: Vec<SAMRecord>,
        repeated: &[RepeatedSpan],
    ) -> HtsResult<()> {
        for (index, vc) in variantContexts.iter().enumerate() {
            let records = if index + 1 == variantContexts.len() {
                Cow::Owned(std::mem::take(&mut reads))
            } else {
                Cow::Borrowed(reads.as_slice())
            };
            let selected = makeRegion(
                records, repeated, vc, Arc::clone(&self.bamHeader), self.indelStartTolerance,
            )?;
            let mut region = AssemblyRegionReads {
                paddedSpan: &selected.paddedSpan,
                reads: selected.reads,
                hardClippedPileupReads: Vec::new(),
                finalized: false,
            };
            let result = assembleReads(
                &mut region, &self.caller, &self.bamHeader, &self.samplesList,
                &mut self.referenceReader, &self.assemblyEngine, &mut self.graph,
                false, false,
            )?;
            self.realignEvidence(&result, &selected.span)?;
            let output = applyToRegionForGenotyping(
                vc, &self.bamHeader, result.regionForGenotyping,
                self.referenceReader.getSequenceDictionary()?, &self.realignmentEngine,
                &self.realignmentArgumentCollection,
            )?;
            self.vcfWriter.add(output).map_err(writerError)?;
        }
        Ok(())
    }

    fn realignEvidence(
        &mut self,
        assemblyResult: &LocalAssembly<'_, '_>,
        callableRegion: &SimpleInterval,
    ) -> HtsResult<()> {
        let mut reads = splitRecordsBySample(
            &self.samplesList, &self.bamHeader,
            assemblyResult.regionForGenotyping.reads.iter().map(Cow::Borrowed),
        )?;
        let haplotypes = assemblyResult.getHaplotypeList();
        let alleles: Vec<_> = haplotypes.iter().map(|h| h.asLikelihoodHaplotype()).collect();
        let reference = alleles.iter().position(|h| h.reference);
        let perSample: Vec<_> = reads.iter().map(Vec::as_slice).collect();
        let mut likelihoods = self.likelihoodCalculationEngine
            .computeReadLikelihoodsWithRecords(&alleles, reference, &perSample, true)?;
        let mut naturalLog = false;
        switchToNaturalLog(&mut likelihoods, &mut naturalLog)?;
        let changes = realignRecordsToTheirBestHaplotypeWithAligner(
            haplotypes, &likelihoods, &perSample, naturalLog,
            assemblyResult.getReferenceHaplotype(), &assemblyResult.paddedReferenceLoc,
            self.caller.getReadToHaplotypeSWParameters()?,
            self.assemblyEngine.smithWatermanImplementation,
        )?;
        let mut samples: Vec<_> = reads.iter_mut().map(Vec::as_mut_slice).collect();
        changeEvidenceRecords(&likelihoods, &mut samples, changes, Cow::Owned)?;

        if let Some(writer) = &mut self.haplotypeBAMWriter {
            // ALL_POSSIBLE_HAPLOTYPES writes the assembly list in its original
            // order. The called-haplotype set is not read in this writer mode.
            let ordered: Vec<_> = haplotypes.iter().collect();
            let output: Vec<Vec<SAMRecord>> = reads.into_iter()
                .map(|group| group.into_iter().map(Cow::into_owned).collect())
                .collect();
            let sampleReads: Vec<_> = output.iter().map(Vec::as_slice).collect();
            writer.writeReadsAlignedToHaplotypes(
                &ordered, &assemblyResult.paddedReferenceLoc, &ordered, &ordered,
                Some((&likelihoods, &sampleReads)), Some(callableRegion),
            )?;
        }
        Ok(())
    }

    pub fn onTraversalSuccess(&self) -> &'static str { "SUCCESS" }

    pub fn closeTool(&mut self) -> HtsResult<()> {
        self.vcfWriter.close().map_err(writerError)
    }
}

fn makeBamWriter(
    output: Option<(&Path, &SAMFileHeader)>,
) -> HtsResult<Option<HaplotypeBAMWriter<SAMFileDestination>>> {
    output.map(|(path, header)| {
        HaplotypeBAMWriter::new(
            WriterType::ALL_POSSIBLE_HAPLOTYPES, path, true, false, header,
        )
    }).transpose()
}

// Barclay resolves plugin arguments before GATKTool initializes its data
// sources. MultiVariantWalker.traverse installs the read header later.
fn prepareReadFilters<'a>(args: &'a ParsedArguments<'_>) -> HtsResult<Vec<Predicate<'a>>> {
    let (mq, length) = readFilterDefaults();
    withReadLengthDefault(args, getDefaultReadFilters(), mq, Some(length))
}

/// Keep the single-reader hot path free of a merging iterator. Multi-input
/// queries, including duplicate paths, must merge before testing any record.
enum ReadInputs<'r, 'a> {
    One(&'r mut IndexedBam),
    Merged(&'r mut ReadsPathDataSource<'a>),
}

impl ReadInputs<'_, '_> {
    fn hasCram(&self) -> bool {
        match self {
            Self::One(source) => source.isCram(),
            Self::Merged(source) => source.has_cram,
        }
    }

    fn sharedHeader(&self) -> HtsResult<Arc<SAMFileHeader>> {
        match self {
            Self::One(source) => source.sharedHeader(),
            Self::Merged(source) => Ok(Arc::new(source.getHeader().tryClone().map_err(internal)?)),
        }
    }

    fn close(self) -> HtsResult<()> {
        match self {
            Self::One(source) => crate::reads_data_source::ReadsDataSource::close(source),
            Self::Merged(source) => source.close(),
        }
    }

    fn appendFilteredReads(
        &mut self,
        span: &SimpleInterval,
        filter: &mut ReadFilter<'_, Predicate<'_>>,
        reads: &mut Vec<SAMRecord>,
    ) -> HtsResult<()> {
        match self {
            Self::One(source) => appendFilteredReads(source.queryWithReadAhead(span)?, filter, reads),
            Self::Merged(source) => appendFilteredReads(
                source.queryMerged(span)?.map(|record| record.map_err(internal)), filter, reads,
            ),
        }
    }
}

// Keep the two prefetched records out of the default silent traversal's
// stack frame. Diagnostic validation and explicit filters can emit messages
// and must observe the original raw-query and passing-read lookahead.
#[inline(never)]
fn appendFilteredReads(
    query: impl Iterator<Item = HtsResult<SAMRecord>>,
    filter: &mut ReadFilter<'_, Predicate<'_>>,
    reads: &mut Vec<SAMRecord>,
) -> HtsResult<()> {
    let mut passing = ReadFilteringIterator::new(query, |record| filter.test(record))?;
    while passing.hasNext() {
        reads.push(passing.next()?);
    }
    Ok(())
}

struct ToolArguments {
    grouping: Grouping,
    indelStartTolerance: i32,
    smithWatermanImplementation: Implementation,
    realignment: RealignmentArgumentCollection,
}

impl ToolArguments {
    fn new(args: &ParsedArguments<'_>) -> HtsResult<Self> {
        let grouping = Grouping::withDefaults(
            args, defaultDistanceToGroupVariants(), defaultMaxGroupedSpan(), defaultReferenceWindowPadding(),
        )?;
        let indelStartTolerance = args.get(INDEL_START_TOLERANCE_LONG_NAME)
            .map(|value| integer(INDEL_START_TOLERANCE_LONG_NAME, value))
            .transpose()?.unwrap_or(DEFAULT_INDEL_START_TOLERANCE);
        // The upstream field is parsed but never overrides the M2 assembler.
        if let Some(value) = args.get(KMER_SIZE_LONG_NAME) {
            integer(KMER_SIZE_LONG_NAME, value)?;
        }
        let smithWatermanImplementation = match args.get("smith-waterman") {
            None | Some("FASTEST_AVAILABLE") => Implementation::FASTEST_AVAILABLE,
            Some("AVX_ENABLED") => Implementation::AVX_ENABLED,
            Some("JAVA") => Implementation::JAVA,
            Some(value) => return Err(Failure(1, format!(
                "Argument smith-waterman has a bad value: {value}. '{value}' is not a valid value for Implementation. Allowed values are Possible values: {{FASTEST_AVAILABLE, AVX_ENABLED, JAVA}} "
            ))),
        };
        let realignment = RealignmentArgumentCollection::new(args)?;
        Ok(Self { grouping, indelStartTolerance, smithWatermanImplementation, realignment })
    }
}

/// Drive the original grouped traversal for an already validated local BAM
/// and variant inputs. The command layer owns the BAM and output factory.
/// The variant walker retains the input-file order of records sharing a site.
#[allow(clippy::too_many_arguments)]
pub fn runTool<W: VariantContextWriter>(
    args: &ParsedArguments<'_>,
    master: &SAMSequenceDictionary,
    source: &mut IndexedBam,
    referencePath: &Path,
    createVCFWriter: impl FnOnce() -> HtsResult<W>,
    defaultToolVCFHeaderLines: impl IntoIterator<Item = VCFMetadataLine>,
    bamOutput: Option<(&Path, &SAMFileHeader)>,
    progress: impl FnMut(&SimpleInterval),
) -> HtsResult<&'static str> {
    let options = ToolArguments::new(args)?;
    let header = source.sharedHeader()?;
    let (walker, _) = ReadTraversal::new(MultiVariantWalker::new(args, master)?, false);
    {
        runPrepared(
            args, options, header, walker, &mut ReadInputs::One(source), Some(referencePath),
            || prepareReadFilters(args), createVCFWriter,
            || Ok(defaultToolVCFHeaderLines), |_| makeBamWriter(bamOutput), progress,
        )
    }
}

#[allow(clippy::too_many_arguments)]
fn runPrepared<'a, W: VariantContextWriter, L: IntoIterator<Item = VCFMetadataLine>>(
    args: &ParsedArguments<'_>,
    options: ToolArguments,
    header: Arc<SAMFileHeader>,
    mut walker: ReadTraversal,
    source: &mut ReadInputs<'_, '_>,
    referencePath: Option<&Path>,
    readFilters: impl FnOnce() -> HtsResult<Vec<Predicate<'a>>>,
    createVCFWriter: impl FnOnce() -> HtsResult<W>,
    defaultToolVCFHeaderLines: impl FnOnce() -> HtsResult<L>,
    createBamWriter: impl FnOnce(&SAMFileHeader) -> HtsResult<Option<HaplotypeBAMWriter<SAMFileDestination>>>,
    mut progress: impl FnMut(&SimpleInterval),
) -> HtsResult<&'static str> {
    let ToolArguments { grouping, indelStartTolerance, smithWatermanImplementation, realignment } = options;
    let variantFilter = makeVariantFilter(enabled(args, DONT_SKIP_ALREADY_FILTERED_VARIANTS_LONG_NAME, false));
    let initialized = {
        FilterAlignmentArtifacts::onTraversalStartWithAligner(
            Arc::clone(&header), walker.getHeaderForVariants(), referencePath, realignment,
            indelStartTolerance, createVCFWriter, defaultToolVCFHeaderLines, createBamWriter,
            smithWatermanImplementation,
        )
    };
    let mut tool = match initialized {
        Ok(tool) => tool,
        Err(error) => {
            let _ = walker.close();
            return Err(error);
        }
    };

    let traversal = (|| -> HtsResult<_> {
        let limits = StartIntervals::beforeTraverse(args, walker.getTraversalIntervals())?;
        let mut filters = readFilters()?;
        let mut filter = ReadFilter::fromList(&mut filters, header.getSequenceDictionary())?;
        // Only the standard stateless read predicates on a silent input can
        // share a query. Retain independent queries for custom filters and
        // for validation modes that can emit per-record diagnostics.
        let reuse = args.get("read-validation-stringency").unwrap_or("SILENT") == "SILENT"
            && args.values("read-filter").is_empty()
            && args.values("inverted-read-filter").is_empty()
            && args.values("disable-read-filter").is_empty()
            && !enabled(args, "disable-tool-default-read-filters", false);
        let mut group = Vec::<VariantContext>::new();
        let mut intervals = Vec::<SimpleInterval>::new();
        let mut flush = |variants: &[VariantContext], spans: &[SimpleInterval]| -> HtsResult<()> {
            if grouping.referenceWindowPadding < 0 {
                return Err(Failure(3,
                    "org.broadinstitute.hellbender.exceptions.GATKException: Reference window starts after the current interval".into()));
            }
            // The tool never reads bases from the padded group context. It
            // queries the individual VC spans and its own reference reader.
            let mut reads = Vec::new();
            let (true, ReadInputs::One(source)) = (reuse, &mut *source) else {
                for span in spans {
                    if let Err(error) = source.appendFilteredReads(span, &mut filter, &mut reads) {
                        return Err(readFailure(error, &reads, variants, indelStartTolerance));
                    }
                }
                return tool.applyToReads(variants, reads, &[]);
            };
            let mut repeated = Vec::new();
            let mut spans = spans.iter().peekable();
            while let Some(span) = spans.next() {
                let start = reads.len();
                // This branch accounts for both lookaheads below. Read
                // the raw cursor directly, without a second prefetch.
                let mut rows = source.query(span)
                    .map_err(|err| readFailure(err, &reads, variants, indelStartTolerance))?;
                // SamReaderQueryingIterator prefetches one raw record and
                // ReadFilteringIterator one passing record. Track the count
                // before the previous predicate, not a second SAM buffer.
                let mut beforePredicate = start;
                while let Some(item) = rows.next() {
                    let read = item.map_err(|err| {
                        let delivered = beforePredicate.saturating_sub(1).max(start);
                        readFailure(err, &reads[..delivered], variants, indelStartTolerance)
                    })?;
                    beforePredicate = reads.len();
                    match filter.test(&read) {
                        Ok(true) => reads.push(read),
                        Ok(false) => {}
                        Err(err) => {
                            // next() fetches the next raw row before the
                            // predicate sees the current one. A failure in
                            // that fetch precedes the predicate exception.
                            let cause = match rows.next() {
                                Some(Err(next)) => next,
                                _ => err,
                            };
                            let delivered = beforePredicate.saturating_sub(1).max(start);
                            return Err(readFailure(
                                cause, &reads[..delivered], variants, indelStartTolerance,
                            ));
                        }
                    }
                }
                let mut extra = 0;
                while spans.next_if(|next| *next == span).is_some() {
                    extra += 1;
                }
                if extra != 0 && reads.len() != start {
                    repeated.push(RepeatedSpan { start, end: reads.len(), extra });
                }
            }
            tool.applyToReads(variants, reads, &repeated)
        };
        walker.traverse(|sourceIndex, vc| {
            if !variantFilter(&vc) {
                return Ok(());
            }
            let start = vc.getStart();
            let interval = SimpleInterval::new(Some(vc.getContig()), start, vc.getEnd())
                .map_err(internal)?;
            if !limits.isWithinInterval(&vc) {
                progress(&interval);
                return Ok(());
            }
            if let (Some(first), Some(last)) = (group.first(), group.last()) {
                if first.getContig() != vc.getContig() ||
                    grouping.startsNewGroup(first.getStart(), last.getStart(), start) {
                    // MultiVariantWalker wraps exceptions raised while an
                    // arriving variant flushes the preceding group.
                    flush(&group, &intervals).map_err(|error| {
                        if error.0 == 69 {
                            return error;
                        }
                        Failure(3, format!(
                            "org.broadinstitute.hellbender.exceptions.GATKException: Exception thrown at {}:{} {}\nCaused by: {}",
                            vc.getContig(), start, describeVariant(args, sourceIndex, &vc), error,
                        ))
                    })?;
                    group.clear();
                    intervals.clear();
                }
            }
            group.push(vc);
            intervals.push(interval);
            progress(intervals.last().expect("just pushed"));
            Ok(())
        })?;
        // afterTraverse runs outside the per-variant exception wrapper.
        if group.is_empty() {
            eprintln!("Error: The requested interval contained no data in source VCF files");
        } else {
            flush(&group, &intervals)?;
        }
        Ok(tool.onTraversalSuccess())
    })();
    let writerResult = tool.closeTool();
    let readerResult = walker.close();
    let result = traversal?;
    writerResult?;
    readerResult?;
    Ok(result)
}

// NameAwareCodec uses the feature tag, or the absolute local path, as
// the source reported by VariantContext.toString on a traversal failure.
#[cold]
fn describeVariant(args: &ParsedArguments<'_>, source: usize, vc: &VariantContext) -> String {
    let Some(raw) = args.values("variant").get(source) else { return vc.to_string() };
    let input = HtsPath::new(raw).ok();
    let name = args.tags("variant").get(source)
        .and_then(Option::as_deref)
        .map(crate::variant_walker_base_native::featureTagName)
        .or_else(|| input.as_ref().and_then(|p| p.getURIPath()))
        .unwrap_or(raw);
    crate::multi_variant_data_source_native::describe(vc, name)
}

const TOOL: &str = "FilterAlignmentArtifacts";

// Inherited VariantWalker and read-filter options follow these declarations
// in the command string written to both the VCF and SAM headers.
const DECLARATIONS: &[(&str, Option<&str>)] = &[
    ("output", None),
    (INDEL_START_TOLERANCE_LONG_NAME, Some("5")),
    (KMER_SIZE_LONG_NAME, Some("21")),
    (DONT_SKIP_ALREADY_FILTERED_VARIANTS_LONG_NAME, Some("false")),
    ("bam-output", None),
    ("smith-waterman", Some("FASTEST_AVAILABLE")),
    ("bwa-mem-index-image", None),
    ("max-reasonable-fragment-length", Some("100000")),
    ("min-aligner-score-difference-per-base", Some("0.2")),
    ("min-mismatch-difference-per-base", Some("0.02")),
    ("num-regular-contigs", Some("250000")),
    ("minimum-seed-length", Some("14")),
    ("drop-ratio", Some("0.2")),
    ("seed-split-factor", Some("0.5")),
    ("ignore-variants-starting-outside-interval", Some("false")),
    ("combine-variants-distance", Some("1000")),
    ("max-distance", Some("10000")),
    ("ref-padding", Some("100")),
];

struct LocalOptions {
    tool: ToolArguments,
    stringency: Option<ValidationStringency>,
    retries: i32,
    seconds: f64,
    shardSize: i32,
    mode: Mode,
}

impl LocalOptions {
    fn new(args: &ParsedArguments<'_>) -> HtsResult<Self> {
        let tool = ToolArguments::new(args)?;
        let stringency = match args.get("read-validation-stringency").unwrap_or("SILENT") {
            "SILENT" => Some(ValidationStringency::SILENT),
            "LENIENT" => Some(ValidationStringency::LENIENT),
            "STRICT" => Some(ValidationStringency::STRICT),
            "null" => None,
            value => return Err(Failure(1, format!(
                "Argument read-validation-stringency has a bad value: {value}. '{value}' is not a valid value for ValidationStringency. Allowed values are Possible values: {{STRICT, LENIENT, SILENT}} "
            ))),
        };
        let shardSize = crate::sharding_vcf_writer_native::maxVariantsPerShard(
            args.get("max-variants-per-shard"),
        )?;
        let (retries, seconds) = ReadToolOptions::parse_numeric(args)?;
        let mode = args.get("variant-output-filtering")
            .filter(|v| *v != "null")
            .map(Mode::from_argument).transpose()?.unwrap_or(Mode::Anywhere);
        Ok(Self { tool, stringency, retries, seconds, shardSize, mode })
    }
}

/// Local command with a pinned BWA image and local human read inputs.
pub fn run_os(args: &[impl AsRef<std::ffi::OsStr>]) -> std::process::ExitCode {
    use ruhtsjdk::htsjdk::samtools::util::{Log, LogLevel};
    let usage = crate::main_program::ToolUsage::FilterAlignmentArtifacts;
    let mut specs = vec![
        Spec::new("output", "O", false, false).required().taggable(),
        Spec::new(INDEL_START_TOLERANCE_LONG_NAME, "", false, false),
        Spec::new(KMER_SIZE_LONG_NAME, "", false, false),
        Spec::new(DONT_SKIP_ALREADY_FILTERED_VARIANTS_LONG_NAME, "", true, false),
        Spec::new("bam-output", "bamout", false, false),
        Spec::new("smith-waterman", "", false, false),
    ];
    specs.extend_from_slice(crate::realignment_argument_collection::ARGUMENTS);
    specs.extend([
        Spec::new("ignore-variants-starting-outside-interval", "", true, false),
        Spec::new("combine-variants-distance", "", false, false),
        Spec::new("max-distance", "", false, false),
        Spec::new("ref-padding", "", false, false),
        crate::multi_variant_input_argument_collection::VARIANT,
        Spec::new("variant-output-filtering", "", false, false),
        Spec::new("reference", "R", false, false).required().taggable(),
        Spec::new("sequence-dictionary", "", false, false).taggable(),
        Spec::new("input", "I", false, true).required().taggable(),
        Spec::new("read-index", "read-index", false, true).taggable(),
        Spec::new("max-variants-per-shard", "", false, false),
        Spec::new("create-output-bam-index", "OBI", true, false),
        Spec::new("create-output-bam-md5", "OBM", true, false),
    ]);
    specs.extend(crate::read_walker_native::ARGS.iter().filter(|s| {
        !matches!(s.name, "input" | "read-index" | "output" | "reference" | "tmp-dir")
    }).copied());
    specs.extend(crate::read_walker_native::library::ARGUMENTS.iter().map(|(spec, _)| *spec));
    specs.extend([
        Spec::new("tmp-dir", "", false, false).taggable(),
        Spec::new("gcs-max-retries", "gcs-retries", false, false),
        Spec::new("gcs-project-for-requester-pays", "", false, false),
        Spec::new(crate::config_factory_native::GATK_CONFIG_FILE_OPTION, "", false, false),
        Spec::new("output-cram-version", "", false, false),
        Spec::new("seconds-between-progress-updates", "", false, false),
        Spec::new("cloud-prefetch-buffer", "CPB", false, false),
        Spec::new("cloud-index-prefetch-buffer", "CIPB", false, false),
        Spec::new("lenient", "LE", true, false),
    ]);
    for field in crate::variant_walker_base_native::OPTIONS {
        if !specs.iter().any(|s| s.name == field.name) {
            specs.push(*field);
        }
    }
    // Barclay checks conversions before required arguments. Keep the
    // required declarations in the order in which they were discovered.
    let required: Vec<_> = specs.iter_mut().filter_map(|s| {
        std::mem::replace(&mut s.required, false).then_some(s.name)
    }).collect();
    crate::queryname_sam::run_cli_with_usage(
        args, &specs, crate::gkl_bgzf::Level::Launcher, Some(usage),
        |args| {
            // Barclay parses the enum before validating required arguments.
            // Explicit null clears the option and survives the parse.
            let level = match args.get("verbosity").unwrap_or("INFO") {
                "null" => None,
                value => Some(LogLevel::valueOf(value).map_err(|_| {
                    usage.print_parse_error_usage();
                    Failure(1, format!("Argument verbosity has a bad value: {value}. '{value}' is not a valid value for LogLevel. Allowed values are Possible values: {{ERROR, WARNING, INFO, DEBUG}} "))
                })?),
            };
            // The required checks below run after type conversion. Reapply
            // Barclay's earlier collection-null check, which is independent of
            // missing arguments. Tagged "null" remains an ordinary filename.
            for (key, alias) in [("variant", "V"), ("input", "I")] {
                let nulls = args.occurrences().filter(|(name, value)|
                    *name == key && *value == Some("null")).count();
                if nulls != 0 && nulls > args.values(key).iter().zip(args.tags(key))
                    .filter(|(value, tag)| value.as_str() == "null" && tag.is_some()).count()
                {
                    usage.print_parse_error_usage();
                    return Err(Failure(1, format!("Non \"null\" value must be provided for '{alias}/{key}'")));
                }
            }
            let options = LocalOptions::new(args).inspect_err(|_| usage.print_parse_error_usage())?;
            crate::required_interval_argument_collection::ReadIntervalOptions::bind(args)
                .inspect_err(|_| usage.print_parse_error_usage())?;
            let (mq, length) = readFilterDefaults();
            let filters = resolveReadFiltersWithStringency(
                args, getDefaultReadFilters(), mq, Some(length), None, true,
            ).inspect_err(|_| usage.print_parse_error_usage())?;
            for name in &required {
                if !args.has(name) || (matches!(*name, "variant" | "input") && args.values(name).is_empty()) {
                    let error = Failure(1, format!("Argument {name} was missing: Argument '{name}' is required"));
                    usage.print_read_interval_error_usage(args, &error);
                    return Err(error);
                }
            }
            // instanceMainPostParseArgs sets logging before checking tmp-dir.
            let level = level.ok_or_else(|| Failure(3, "java.lang.NullPointerException".into()))?;
            Ok((options, filters, level))
        },
        |parsed, temp, (options, filters, level)| {
            Log::withLogLevel(level, || crate::command_line_program_native::withVerbosity(Some(level.name()), || {
                // CommandLineProgram sets up the temporary directory before cloud defaults.
                if options.retries < 0 {
                    return Err(Failure(3, "java.lang.IllegalArgumentException: maxRetries must be >= 0".into()));
                }
                for warning in &parsed.warnings {
                    eprintln!("WARN  NamedArgumentDefinition - {warning}");
                }
                if crate::command_line_program_native::warnEnabled() {
                    crate::tool_status::warnOnToolStatus(TOOL, crate::tool_status::ToolStatus::Experimental);
                }
                runLocal(parsed, options, filters, temp).inspect_err(|e| usage.print_read_interval_error_usage(parsed, e))
            }))
        },
    )
}

// The filtering writer borrows its destination, which must therefore live
// across the entire traversal and through closeTool, including error paths.
struct Output<'a> {
    unfiltered: &'a mut Option<Box<dyn VariantContextWriter>>,
    intervals: &'a [SimpleInterval],
    dictionary: Option<SAMSequenceDictionary>,
    mode: Mode,
    shardSize: i32,
}

impl<'a> Output<'a> {
    fn open(mut self, args: &ParsedArguments<'_>, path: &str) -> HtsResult<Box<dyn VariantContextWriter + 'a>> {
        let writer = if self.shardSize > 0 {
            VariantWalkerBase::createVCFWriterWithShardLimit(
                args, &mut self.dictionary, path, self.shardSize,
            )?
        } else {
            VariantWalkerBase::writerWithOptions(args, &mut self.dictionary, path, false, true, None)?
        };
        if self.mode == Mode::Anywhere {
            return Ok(writer);
        }
        let destination = self.unfiltered.insert(writer);
        let filtered = IntervalFilteringVcfWriter::new(
            destination.as_mut(), self.intervals, self.mode,
            crate::command_line_program_native::infoEnabled(),
        )?;
        Ok(Box::new(filtered))
    }
}

fn runLocal(
    args: &ParsedArguments<'_>,
    options: LocalOptions,
    filters: ResolvedReadFilters,
    temp: Option<&Path>,
) -> HtsResult<()> {
    let filters = filters.predicates(args)?;
    let master = crate::gatk_tool_native::load_master_for_reads(args)?;
    let referenceFile = crate::queryname_sam::scalarGATKPath(args, "reference")
        .map(HtsPath::new).transpose().map_err(user)?;
    let referencePath = referenceFile.as_ref().map(IOPath::toPath).transpose().map_err(user)?;
    let reference = referencePath.map(ReferenceContext::new).transpose()?;
    let result = (|| -> HtsResult<_> {
        let reads = args.values("input");
        let indices = args.values("read-index");
        let cache = (!args.values("intervals").is_empty() || !args.values("exclude-intervals").is_empty())
            && !enabled(args, "disable-bam-index-caching", false);
        let (mut single, mut merged);
        // The common constructor checks CRAM reference requirements before
        // reporting a mismatched number of explicit indices.
        let mut source = if let ([input], 0 | 1) = (reads, indices.len()) {
            single = IndexedBam::openWithOptions(
                input, indices.first().map(String::as_str), referencePath, options.stringency, cache,
            )?;
            ReadInputs::One(&mut single)
        } else {
            merged = ReadsPathDataSource::newWithReader(args, referencePath, |source, _, index| {
                IndexedBam::openReader(source, index, Some((referencePath, options.stringency, cache)))
                    .map(|(reader, _)| reader)
            })?;
            ReadInputs::Merged(&mut merged)
        };
        let result = (|| -> HtsResult<_> {
            let header = source.sharedHeader()?;
            let output = args.get("output").ok_or("Missing output")?;
            let bam = args.get("bam-output").filter(|s| *s != "null");
            let addCommand = enabled(args, "add-output-vcf-command-line", true);
            let command = if addCommand || (bam.is_some() && enabled(args, "add-output-sam-program-record", true)) {
                crate::variant_walker_base_native::getCommandLine(args, TOOL, DECLARATIONS)?
            } else {
                String::new()
            };
            let walker = MultiVariantWalker::newWithReads(
                args, master.as_ref(), reference.as_ref().map(ReferenceContext::getSequenceDictionary).transpose()?,
                header.getSequenceDictionary(), source.hasCram(), temp,
            )?;
            let mut unfiltered = None;
            let intervals = if options.mode == Mode::Anywhere {
                Vec::new()
            } else {
                if args.values("intervals").is_empty() && args.values("exclude-intervals").is_empty() {
                    let _ = walker.close();
                    return Err(Failure(1, "Argument -L or -XL was missing: Intervals are required if --variant-output-filtering was specified or if the tool uses interval filtering.".into()));
                }
                walker.getTraversalIntervals().to_vec()
            };
            // GATKTool.onStartup creates the progress meter after dictionary,
            // interval and output-filter validation, before any writer opens.
            if !(options.seconds > 0.0) {
                let _ = walker.close();
                return Err(Failure(3, "java.lang.IllegalArgumentException: secondsBetweenUpdates must be > 0.0".into()));
            }
            let (walker, dictionary) = ReadTraversal::new(
                walker, enabled(args, "create-output-variant-index", true),
            );
            let destination = Output {
                unfiltered: &mut unfiltered,
                intervals: &intervals,
                dictionary,
                mode: options.mode,
                shardSize: options.shardSize,
            };
            let headerLines = || -> HtsResult<_> {
                let mut lines = Vec::new();
                if addCommand {
                    crate::variant_walker_base_native::addCommandLine(&mut lines, TOOL, &command)?;
                }
                Ok(lines)
            };
            let createBamWriter = |reads: &SAMFileHeader| {
                let Some(raw) = bam else { return Ok(None) };
                let file = HtsPath::new(raw).map_err(user)?;
                let path = file.toPath().map_err(user)?;
                let mut sam = reads.tryClone().map_err(internal)?;
                crate::queryname_sam::getHeaderForSAMWriterWithCommand(
                    TOOL, &mut sam, args, || Ok(command.clone()),
                )?;
                // The tool requests index=true and md5=false directly,
                // independent of the generic GATKTool BAM output arguments.
                makeBamWriter(Some((path, &sam)))
            };
            {
                runPrepared(
                    args, options.tool, header, walker, &mut source, referencePath,
                    || Ok(filters), || destination.open(args, output), headerLines, createBamWriter, |_| {},
                )
            }
        })();
        let close = source.close();
        let success = result?;
        close?;
        Ok(success)
    })();
    let close = reference.map(ReferenceContext::close).transpose();
    let success = result?;
    close?;
    println!("Tool returned:\n{success}");
    Ok(())
}
