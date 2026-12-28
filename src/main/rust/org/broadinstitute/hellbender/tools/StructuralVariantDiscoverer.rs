//! Query-name traversal of previously aligned human assembly contigs.
//! The walker keeps one group of SAM records until the next name arrives.
#![allow(non_snake_case)]

use crate::{
    annotated_variant_producer::filterMergedVariantList,
    base_utils::simpleReverseComplement,
    cnv_input_reader::loadCNVCalls,
    failure::{Failure, HtsResult},
    gatksv_vcf_constants::{CONTIG_NAMES, CPX_SV_REF_SEGMENTS},
    queryname_sam::sam_error,
    read_walker_native::mapped,
    reference_context_native::ReferenceContext,
    reference_spark_source::ReferenceSparkSource,
    simple_interval::SimpleInterval,
    utils_reference_bases_native::ReferenceBases,
    structural_variation_discovery_arguments::DiscoverVariantsFromContigAlignmentsArgumentCollection as Args,
    sv_aligned_contig::AlignedContig,
    sv_alignment_interval::AlignmentInterval,
    sv_annotation_utils::{getAttributeAsStringList, getCanonicalChromosomes, getSampleId},
    sv_chimeric_alignment_evidence::SimpleNovelAdjacencyAndChimericAlignmentEvidence as Evidence,
    sv_contig_chimeric_alignment_interpreter::{inferSimpleTypeFromNovelAdjacency, parseOneContig},
    sv_cpx_variant_canonical_representation::CpxVariantCanonicalRepresentation as Cpx,
    sv_cpx_variant_inducing_assembly_contig::CpxVariantInducingAssemblyContig as CpxContig,
    sv_cpx_variant_interpreter::{getOneVariantFromOneContig, toVariantContext},
    sv_fine_tuned_alignments::{
        AlignmentSignatureBasicType as Signature, AssemblyContigWithFineTunedAlignments as FineTuned,
    },
    sv_novel_adjacency::{NovelAdjacencyAndAltHaplotype as Adjacency, ResolvedVariant},
    sv_segmented_cpx_variant_simple_variant_extractor::{
        filterByAttributes, removeDuplicates, MultiSegmentsCpxVariantExtractor, RelevantAttributes,
        ZeroAndOneSegmentCpxVariantExtractor,
    },
    sv_simple_chimera::SimpleChimera,
    sv_vcf_reader::LabeledSVIntervalTree,
    sv_vcf_writer::writeVCF,
    variant_walker::native::user,
};
use ruhtsjdk::htsjdk::{
    samtools::{reference::ReferenceSequence, SAMFileHeader, SAMRecord, SAMSequenceDictionary, SortOrder},
    variant::{variantcontext::VariantContext, vcf::VCFMetadataLine},
};
use rupicard_jdk::java::{
    lang::object::{JavaEq, JavaHash},
    util::{hash_map::HashMap as JavaMap, linked_hash_set::LinkedHashSet},
};
use std::{cell::RefCell, collections::HashMap, rc::Rc};

const SCORE_DIFF_TOLERANCE: f64 = 0.0;

// The inference routines use the shared SV reference interface. Keep the
// ReadWalker cache and its IUPAC normalization instead of reopening FASTA
// for each variant, which would preserve masked and ambiguous bases.
struct WalkerReference<'r>(Option<RefCell<&'r mut ReferenceContext>>);

impl WalkerReference<'_> {
    fn window(&self, interval: &SimpleInterval) -> HtsResult<Vec<u8>> {
        // ReferenceContext.getBases(SimpleInterval) returns an empty array
        // with no backing source. Only downstream allele construction fails.
        let Some(reference) = &self.0 else { return Ok(Vec::new()) };
        let mut context = reference.borrow_mut();
        let bases = context.getBases(interval.getContig(), interval.getStart(), interval.getEnd())?;
        Ok(bases.into_owned())
    }
}

impl ReferenceSparkSource for WalkerReference<'_> {
    fn getBases<'i>(&self, interval: &'i SimpleInterval) -> HtsResult<impl AsRef<[u8]> + 'i> {
        self.window(interval)
    }

    fn getReferenceBases<'i>(&self, interval: &'i SimpleInterval) -> HtsResult<ReferenceBases<'i>> {
        let name = interval.getContig();
        let index = match &self.0 {
            Some(context) => context.borrow().getSequenceDictionary()?.getSequenceIndex(name),
            None => -1,
        };
        ReferenceBases::new(ReferenceSequence::new(name, index, self.window(interval)?), interval)
    }

    fn getReferenceSequenceDictionary(
        &self,
        _reads: Option<&SAMSequenceDictionary>,
    ) -> HtsResult<Option<SAMSequenceDictionary>> {
        self.0.as_ref().map(|context| {
            context.borrow().getSequenceDictionary().cloned()
        }).transpose()
    }
}

struct ComplexKey(Cpx);

impl JavaHash for ComplexKey {
    fn java_hash(&self) -> i32 {
        self.0.hashCode()
    }
}

impl JavaEq for ComplexKey {
    fn java_equals(&self, other: &Self) -> bool {
        self.0.equals(Some(&other.0))
    }
}

#[derive(Clone)]
struct SimpleKey(Rc<Adjacency>);

impl JavaHash for SimpleKey {
    fn java_hash(&self) -> i32 {
        self.0.hashCode()
    }
}

impl JavaEq for SimpleKey {
    fn java_equals(&self, other: &Self) -> bool {
        self.0.equals(Some(&other.0))
    }
}

fn unsupportedMap<T>(_: T) -> Failure {
    Failure(69, "JDK tree bins are unavailable for structural variant evidence".into())
}

type EvidenceMap = JavaMap<SimpleKey, Vec<SimpleChimera>>;

fn addEvidence(
    map: &mut EvidenceMap,
    adjacency: Adjacency,
    chimera: SimpleChimera,
) -> HtsResult<()> {
    let key = SimpleKey(Rc::new(adjacency));
    if let Some(support) = map.getMut(&key).map_err(unsupportedMap)? {
        support.push(chimera);
    } else {
        map.put(key, vec![chimera]).map_err(unsupportedMap)?;
    }
    Ok(())
}

// Iterate in Java HashMap order while transferring ownership to the evidence
// objects. The adjacency sequences and the supporting reads are not cloned.
fn drainEvidence(
    mut map: EvidenceMap,
    mut accept: impl FnMut(Adjacency, Vec<SimpleChimera>) -> HtsResult<()>,
) -> HtsResult<()> {
    let keys: Vec<_> = map.keySet().map_err(unsupportedMap)?.cloned().collect();
    for key in keys {
        let evidence = map.remove(&key).map_err(unsupportedMap)?
            .ok_or_else(|| Failure(3, "Lost a structural variant evidence key".into()))?;
        let adjacency = Rc::try_unwrap(key.0)
            .map_err(|_| Failure(3, "Unexpected alias of a structural variant evidence key".into()))?;
        accept(adjacency, evidence)?;
    }
    Ok(())
}

pub struct StructuralVariantDiscoverer<'a> {
    sampleId: Option<&'a str>,
    refDict: &'a SAMSequenceDictionary,
    cnvCalls: Option<LabeledSVIntervalTree<VariantContext>>,
    canonicalChromosomes: LinkedHashSet<&'a str>,
    currentContigName: Option<String>,
    readsForCurrentContig: Vec<SAMRecord>,
    simpleEvidenceForNovelAdjacencyMap: EvidenceMap,
    complexEventContigsMap: JavaMap<ComplexKey, Vec<CpxContig>>,
    complexContigs: Vec<FineTuned>,
}

impl<'a> StructuralVariantDiscoverer<'a> {
    pub fn requiresReads() -> bool {
        true
    }

    pub fn requiresReference() -> bool {
        true
    }

    pub fn getDefaultReadFilters() -> [fn(&SAMRecord) -> bool; 2] {
        [mapped, |read| !read.isSecondaryAlignment()]
    }

    pub fn onTraversalStart(
        header: &'a SAMFileHeader,
        cnvCallsFile: Option<&str>,
        nonCanonicalChromosomeNamesFile: Option<&str>,
    ) -> HtsResult<Self> {
        if header.getSortOrder() != SortOrder::queryname {
            return Err(user("This tool requires a queryname-sorted source of reads."));
        }
        let sampleId = getSampleId(header)?;
        let refDict = header.getSequenceDictionary();
        let cnvCalls = cnvCallsFile.map(|path| loadCNVCalls(Some(path), header)).transpose()?;
        let canonicalChromosomes = getCanonicalChromosomes(nonCanonicalChromosomeNamesFile, refDict)?;
        Ok(Self {
            sampleId,
            refDict,
            cnvCalls,
            canonicalChromosomes,
            currentContigName: None,
            readsForCurrentContig: Vec::new(),
            simpleEvidenceForNovelAdjacencyMap: JavaMap::withCapacity(10_000).expect("valid capacity"),
            complexEventContigsMap: JavaMap::withCapacity(1_000).expect("valid capacity"),
            complexContigs: Vec::new(),
        })
    }

    /// The caller applies the ReadWalker filters before dispatching each read.
    pub fn apply(&mut self, read: SAMRecord) -> HtsResult<()> {
        let name = read.tryGetReadName().map_err(sam_error)?
            .ok_or_else(|| Failure(3, "java.lang.NullPointerException".into()))?;
        if self.currentContigName.as_deref() != Some(name) {
            if !self.readsForCurrentContig.is_empty() {
                self.processContigAlignments()?;
                self.readsForCurrentContig.clear();
            }
            self.currentContigName = Some(name.to_owned());
        }
        self.readsForCurrentContig.push(read);
        Ok(())
    }

    fn processContigAlignments(&mut self) -> HtsResult<()> {
        let contigName = self.currentContigName.as_deref()
            .ok_or_else(|| Failure(3, "java.lang.NullPointerException".into()))?;
        let mut intervals = Vec::with_capacity(self.readsForCurrentContig.len());
        let mut sequence = None;
        for read in &self.readsForCurrentContig {
            if !read.getSupplementaryAlignmentFlag() {
                let bases = read.tryGetReadBases().map_err(sam_error)?.unwrap_or_default();
                // The original walker uses the last primary line in the group.
                sequence = Some((bases, read.getReadNegativeStrandFlag()));
            }
            intervals.push(AlignmentInterval::fromRead(read)?);
        }
        let (bases, reverse) = sequence.ok_or_else(|| user(format!("No primary line for {contigName}")))?;
        let sequence = if reverse { simpleReverseComplement(bases) } else { bases.to_vec() };
        let mut aligned = AlignedContig::new(contigName.to_owned(), sequence, Some(intervals))?;
        if !aligned.hasGoodMQ() {
            return Ok(());
        }
        let configurations = aligned.reconstructContigFromBestConfiguration(
            &self.canonicalChromosomes, SCORE_DIFF_TOLERANCE,
        )?;
        for configuration in configurations {
            match configuration.getAlignmentSignatureBasicType() {
                Signature::SIMPLE_CHIMERA => {
                    if SimpleChimera::splitPairStrongEnoughEvidenceForCA(
                        configuration.getHeadAlignment()?, configuration.getTailAlignment()?,
                    ) {
                        let chimera = configuration.extractSimpleChimera(self.refDict)?;
                        let adjacency = Adjacency::new(
                            &chimera, configuration.getContigSequence(), self.refDict,
                        )?;
                        addEvidence(&mut self.simpleEvidenceForNovelAdjacencyMap, adjacency, chimera)?;
                    }
                }
                Signature::COMPLEX => {
                    let (event, contig) = getOneVariantFromOneContig(&configuration, self.refDict)?;
                    let key = ComplexKey(event);
                    if let Some(group) = self.complexEventContigsMap.getMut(&key).map_err(unsupportedMap)? {
                        group.push(contig);
                    } else {
                        self.complexEventContigsMap.put(key, vec![contig]).map_err(unsupportedMap)?;
                    }
                    self.complexContigs.push(configuration);
                }
                _ => {}
            }
        }
        Ok(())
    }

    pub fn onTraversalSuccess(
        self,
        reference: &impl ReferenceSparkSource,
        discoverStageArgs: &Args,
        outputVCFName: &str,
        defaultToolVCFHeaderLines: impl IntoIterator<Item = VCFMetadataLine>,
        logger: Option<&mut dyn FnMut(&str)>,
    ) -> HtsResult<()> {
        let dictionary = self.refDict;
        let filtered = filterMergedVariantList(self.collectVariants(reference)?, discoverStageArgs)?;
        writeVCF(filtered, outputVCFName, dictionary, defaultToolVCFHeaderLines, logger)
    }

    fn collectVariants(
        mut self,
        reference: &impl ReferenceSparkSource,
    ) -> HtsResult<Vec<VariantContext>> {
        if !self.readsForCurrentContig.is_empty() {
            self.processContigAlignments()?;
        }
        let sample = self.sampleId;
        let dictionary = self.refDict;
        let calls = self.cnvCalls.as_ref();
        let mut variants = Vec::with_capacity(2 * self.simpleEvidenceForNovelAdjacencyMap.size().map_err(unsupportedMap)?);
        drainEvidence(self.simpleEvidenceForNovelAdjacencyMap, |adjacency, support| {
            let types = adjacency.toSimpleOrBNDTypes(reference)?;
            variants.extend(Evidence::new(adjacency, support)
                .toVariantContexts(&types, sample, dictionary, calls)?);
            Ok(())
        })?;

        let mut multiSegmentVariants = Vec::with_capacity(self.complexEventContigsMap.size().map_err(unsupportedMap)?);
        for (key, contigs) in self.complexEventContigsMap.entrySet().map_err(unsupportedMap)? {
            let vc = toVariantContext(&key.0, contigs, reference)?;
            if getAttributeAsStringList(&vc, CPX_SV_REF_SEGMENTS).len() < 2 {
                variants.extend(ZeroAndOneSegmentCpxVariantExtractor::extract(&vc, reference)?);
            } else {
                multiSegmentVariants.push(vc);
            }
        }

        let mut attributes = Vec::with_capacity(multiSegmentVariants.len());
        let mut byContig = HashMap::new();
        for vc in &multiSegmentVariants {
            let index = attributes.len();
            attributes.push(RelevantAttributes::new(vc)?);
            for name in getAttributeAsStringList(vc, CONTIG_NAMES) {
                byContig.insert(name, index);
            }
        }
        let mut reinterpret = JavaMap::new();
        for configuration in &self.complexContigs {
            let aligned = configuration.getSourceContig();
            if !byContig.contains_key(aligned.getContigName()) || aligned.getAlignments().len() <= 1 {
                continue;
            }
            for chimera in parseOneContig(
                aligned, dictionary, true, Args::DEFAULT_MIN_ALIGNMENT_LENGTH,
                Args::CHIMERIC_ALIGNMENTS_HIGHMQ_THRESHOLD, true,
            )? {
                let key = Adjacency::new(&chimera, aligned.getContigSequence(), dictionary)?;
                addEvidence(&mut reinterpret, key, chimera)?;
            }
        }
        let mut reinterpreted = Vec::new();
        drainEvidence(reinterpret, |adjacency, support| {
            let inferred = inferSimpleTypeFromNovelAdjacency(&adjacency, reference)?;
            let variant = Evidence::new(adjacency, support)
                .produceAnnotatedVcFromAssemblyEvidence(
                    &ResolvedVariant::Simple(inferred), dictionary, calls, sample,
                )?
                .makeOwned()
                .map_err(|e| Failure(3, e.to_string()))?;
            reinterpreted.push(variant);
            Ok(())
        })?;
        let mut extracted = Vec::new();
        for vc in &multiSegmentVariants {
            extracted.extend(MultiSegmentsCpxVariantExtractor::extract(vc, reference)?);
        }
        let consistent = filterByAttributes(
            &reinterpreted,
            |name| byContig.get(name).map(|&index| &attributes[index]),
            reference,
        )?;
        variants.extend(removeDuplicates(&extracted, &consistent)?);
        Ok(variants)
    }
}

/// Traverse local assembled reads using the caller's validated header and
/// already-open reference. Keep header construction with the command layer.
#[allow(clippy::too_many_arguments)]
pub fn runTool(
    header: &SAMFileHeader,
    reads: impl IntoIterator<Item = HtsResult<SAMRecord>>,
    reference: &mut ReferenceContext,
    discoverStageArgs: &Args,
    cnvCallsFile: Option<&str>,
    nonCanonicalChromosomeNamesFile: Option<&str>,
    outputVCFName: &str,
    defaultToolVCFHeaderLines: impl IntoIterator<Item = VCFMetadataLine>,
    logger: Option<&mut dyn FnMut(&str)>,
) -> HtsResult<()> {
    let mut walker = StructuralVariantDiscoverer::onTraversalStart(
        header, cnvCallsFile, nonCanonicalChromosomeNamesFile,
    )?;
    let filters = StructuralVariantDiscoverer::getDefaultReadFilters();
    for read in reads {
        let read = read?;
        if filters.iter().all(|filter| filter(&read)) {
            walker.apply(read)?;
        }
    }
    walker.onTraversalSuccess(
        &WalkerReference(Some(RefCell::new(reference))),
        discoverStageArgs,
        outputVCFName,
        defaultToolVCFHeaderLines,
        logger,
    )
}

pub(crate) use cli::run_os;

mod cli {
    use super::*;
    use crate::{
        apply_bqsr_unique_arguments::integer,
        gatk_tool_native::{load_master_for_reads, sequences, InputHeaders},
        main_program::ToolUsage,
        queryname_sam::{exception, getCommandLine, run_cli_with_usage, scalarGATKPath},
        read_walker_native::{self, ReadsPathDataSource, sam::{
            resolveReadFiltersWithStringency, sam_specs, ResolvedReadFilters,
        }},
        variant_walker_base_native::addCommandLine,
    };
    use ruhtsjdk::htsjdk::io::{HtsPath, IOPath};
    use rupicard_barclay::argparser::command_line_argument_parser::{
        ArgumentSpec as Spec, ParsedArguments,
    };
    use rupicard_jdk::java::lang::{double::parseDouble, j_str::JStr};
    use std::{ffi::OsString, process::ExitCode};

    const TOOL: &str = "StructuralVariantDiscoverer";
    const EXTRA: &[Spec<'static>] = &[
        Spec::new("non-canonical-contig-names-file", "alt-tigs", false, false),
        Spec::new("min-align-length", "", false, false),
        Spec::new("min-mq", "mq", false, false),
        Spec::new("truth-vcf", "", false, false),
        Spec::new("assembly-imprecise-evidence-overlap-uncertainty", "", false, false),
        Spec::new("imprecise-variant-evidence-threshold", "", false, false),
        Spec::new("cnv-calls", "", false, false),
        Spec::new("truth-interval-padding", "", false, false),
        Spec::new("max-callable-imprecise-deletion-size", "", false, false),
        Spec::new("debug-mode", "", true, false),
        Spec::new(crate::config_factory_native::GATK_CONFIG_FILE_OPTION, "", false, false),
        Spec::new("sequence-dictionary", "sequence-dictionary", false, false).taggable(),
        Spec::new("seconds-between-progress-updates", "seconds-between-progress-updates", false, false),
        Spec::new("create-output-variant-index", "OVI", true, false),
        Spec::new("create-output-variant-md5", "OVM", true, false),
        Spec::new("max-variants-per-shard", "", false, false),
        Spec::new("lenient", "LE", true, false),
        Spec::new("cloud-prefetch-buffer", "CPB", false, false),
        Spec::new("cloud-index-prefetch-buffer", "CIPB", false, false),
        Spec::new("sites-only-vcf-output", "", true, false),
        Spec::new("gcs-max-retries", "gcs-retries", false, false),
        Spec::new("gcs-project-for-requester-pays", "", false, false),
    ];

    struct Bound {
        minAlignLength: Option<i32>,
        minMQ: Option<i32>,
        seconds: f64,
        filters: ResolvedReadFilters,
    }

    fn bind(args: &ParsedArguments<'_>) -> HtsResult<Bound> {
        // These two fields are boxed. Java unboxes them in filterMergedVariantList,
        // only after traversal and the final contig have completed.
        let boxed = |name, default| match args.get(name) {
            None => Ok(Some(default)),
            Some("null") => Ok(None),
            Some(raw) => integer(name, raw).map(Some),
        };
        let minAlignLength = boxed("min-align-length", Args::DEFAULT_MIN_ALIGNMENT_LENGTH)?;
        let minMQ = boxed("min-mq", Args::ASSEMBLY_ALIGNMENT_MQ_FILTER_DEFAULT)?;
        let primitive = |name, alias: &str| -> HtsResult<Option<i32>> {
            match args.get(name) {
                None => Ok(None),
                Some("null") => Err(Failure(1, format!(
                    "Illegal argument value: Argument '{alias}' is not a nullable argument type."
                ))),
                Some(raw) => integer(name, raw).map(Some),
            }
        };
        // The standalone walker binds these fields but does not run the
        // discovery pipeline's additional validate() or truth comparison.
        for name in [
            "assembly-imprecise-evidence-overlap-uncertainty",
            "imprecise-variant-evidence-threshold",
            "truth-interval-padding",
            "max-callable-imprecise-deletion-size",
        ] {
            primitive(name, name)?;
        }
        let nulls = args.occurrences().filter(|item| *item == ("input", Some("null"))).count();
        if nulls != 0 && nulls > args.values("input").iter().zip(args.tags("input"))
            .filter(|(path, tag)| path.as_str() == "null" && tag.is_some()).count()
        {
            return Err(Failure(1, "Non \"null\" value must be provided for 'I/input'".into()));
        }
        let seconds = match args.get("seconds-between-progress-updates") {
            None => 10.0,
            Some("null") => return Err(Failure(1, concat!(
                "Illegal argument value: Argument 'seconds-between-progress-updates/",
                "seconds-between-progress-updates' is not a nullable argument type.",
            ).into())),
            Some(raw) => parseDouble(&JStr::from(raw)).map_err(|_| Failure(1, format!(
                "Argument seconds-between-progress-updates has a bad value: {raw}. Failure constructing 'Double' from the string '{raw}'."
            )))?,
        };
        if let Some(value) = primitive("max-variants-per-shard", "max-variants-per-shard")? {
            if value < 0 {
                return Err(Failure(1, format!(
                    "Argument max-variants-per-shard has a bad value: {value}. minimum allowed value 0"
                )));
            }
        }
        primitive("cloud-prefetch-buffer", "CPB/cloud-prefetch-buffer")?;
        primitive("cloud-index-prefetch-buffer", "CIPB/cloud-index-prefetch-buffer")?;
        primitive("gcs-max-retries", "gcs-retries/gcs-max-retries")?;
        let stringency = args.get("read-validation-stringency").filter(|s| *s != "null");
        let (filters, ()) = resolveReadFiltersWithStringency(
            args, &["MappedReadFilter", "NotSecondaryAlignmentReadFilter"],
            10, None, stringency, || {
                for name in ["outputVCFName", "input", "reference"] {
                    if args.get(name).is_none() {
                        return Err(Failure(1, format!(
                            "Argument {name} was missing: Argument '{name}' is required"
                        )));
                    }
                }
                Ok(())
            },
        )?;
        Ok(Bound { minAlignLength, minMQ, seconds, filters })
    }

    fn execute(args: &ParsedArguments<'_>, bound: Bound) -> HtsResult<()> {
        let mut filters = bound.filters.predicates(args)?;
        let master = load_master_for_reads(args)?;
        let referencePath = scalarGATKPath(args, "reference")
            .map(HtsPath::new).transpose().map_err(user)?;
        let path = referencePath.as_ref().map(IOPath::toPath).transpose().map_err(user)?;
        let mut reference = path.map(ReferenceContext::new).transpose()?;
        let result = (|| -> HtsResult<()> {
            let dictionary = reference.as_ref().map(ReferenceContext::getSequenceDictionary).transpose()?;
            let bounded = !args.values("intervals").is_empty() || !args.values("exclude-intervals").is_empty();
            let cache = bounded && args.get("disable-bam-index-caching") != Some("true");
            let stringency = args.get("read-validation-stringency").or(Some("SILENT")).filter(|v| *v != "null");
            let mut source = ReadsPathDataSource::newWithStringency(args, path, cache, stringency)?;
            // The walker borrows sample and dictionary strings until VCF close.
            // Keep a shared header independent of the mutable query iterator.
            let header = source.getSharedHeader();
            let reads = header.getSequenceDictionary();
            let (intervals, unmapped) = if bounded {
                let best = master.as_ref().or(dictionary).unwrap_or(reads);
                let specs = args.values("intervals").iter().map(String::as_str).collect::<Vec<_>>();
                crate::required_interval_argument_collection::collectionWithFiles(&specs, args, best)?
                    .getReadTraversalParameters(best)?
            } else {
                (Vec::new(), false)
            };
            if (master.is_some() || dictionary.is_some())
                && args.get("disable-sequence-dictionary-validation") != Some("true")
            {
                let mut inputs = InputHeaders::forVariantWalker(master.as_ref(), dictionary)?;
                inputs.reads = Some(sequences(reads)?);
                inputs.has_cram = source.has_cram;
                inputs.validate_sequence_dictionaries(None, &[])?;
            }
            if !(bound.seconds > 0.0) {
                return Err(exception("java.lang.IllegalArgumentException",
                    "secondsBetweenUpdates must be > 0.0"));
            }
            if !intervals.is_empty() || unmapped {
                source.requireTraversalIndexes()?;
            }
            if !unmapped && intervals.len() <= 1 {
                source.prepare_sam_input(args);
            }
            let mut walker = StructuralVariantDiscoverer::onTraversalStart(
                header.as_ref(),
                args.get("cnv-calls").filter(|v| *v != "null"),
                args.get("non-canonical-contig-names-file").filter(|v| *v != "null"),
            )?;
            read_walker_native::filter_options::native::checkResolvedInstances(args)?;
            let total = source.traverseIntervals(
                &intervals, unmapped, &mut filters, &mut walker, |walker, read| walker.apply(read),
            )?;
            let info = matches!(args.get("verbosity").unwrap_or("INFO"), "INFO" | "DEBUG");
            if info {
                read_walker_native::logFilterSummary(&filters, total);
            }
            let variants = walker.collectVariants(&WalkerReference(reference.as_mut().map(RefCell::new)))
                .map_err(|error| {
                    if error.0 == 3 && error.1 == "Null alleles are not supported" {
                        exception("java.lang.IllegalArgumentException", error.1)
                    } else {
                        error
                    }
                })?;
            let required = |value: Option<i32>, field: &str| {
                value.ok_or_else(|| exception("java.lang.NullPointerException", format!(
                    "Cannot invoke \"java.lang.Integer.intValue()\" because \"discoveryArgs.{field}\" is null"
                )))
            };
            let stage = Args {
                minMQ: required(bound.minMQ, "minMQ")?,
                minAlignLength: required(bound.minAlignLength, "minAlignLength")?,
            };
            let filtered = filterMergedVariantList(variants, &stage)?;
            let mut lines = Vec::new();
            if args.get("add-output-vcf-command-line") != Some("false") {
                addCommandLine(&mut lines, TOOL, &getCommandLine(TOOL, args))?;
            }
            let output = args.get("outputVCFName").filter(|path| *path != "null");
            // SVVCFWriter uses an OutputStream and clears writer options.
            // ReadWalker index and MD5 flags do not turn on sidecars here.
            let mut logger = |message: &str| {
                if info { eprintln!("{message}"); }
            };
            crate::sv_vcf_writer::writeVCFWithOptionalName(
                filtered, output, reads, lines, Some(&mut logger),
            )
        })();
        let closed = reference.map_or(Ok(()), ReferenceContext::close);
        result.and(closed)
    }

    pub(crate) fn run_os(args: &[OsString]) -> ExitCode {
        let mut specs = sam_specs(true, EXTRA);
        for spec in &mut specs {
            if spec.name == "output" {
                // String field, unlike the GATKPath of a SAM-producing walker.
                *spec = Spec::new("outputVCFName", "O", false, false);
            }
            if matches!(spec.name, "input" | "reference") {
                spec.required = false;
            }
            if matches!(spec.name, "input" | "read-index" | "reference" | "tmp-dir") {
                spec.taggable = true;
            }
        }
        let usage = ToolUsage::StructuralVariantDiscoverer;
        run_cli_with_usage(
            args, &specs, crate::gkl_bgzf::Level::Writer, Some(usage),
            |parsed| {
                let level = parsed.get("verbosity");
                let setup = crate::command_line_program_native::withVerbosity(
                    level.filter(|v| *v != "null"), || bind(parsed),
                );
                if matches!(&setup, Err(problem) if problem.0 == 1) {
                    usage.print_parse_error_usage();
                }
                let bound = setup?;
                if level == Some("null") {
                    return Err(Failure(3, "java.lang.NullPointerException".into()));
                }
                Ok(bound)
            },
            |parsed, _, bound| execute(parsed, bound),
        )
    }
}
