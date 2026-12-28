//! CombineGVCFs germline traversal. Keep only the open blocks for each
//! sample, and close them at variant positions and requested band boundaries.
#![allow(non_snake_case)]
use crate::{
    apply_bqsr_unique_arguments::integer,
    command_line_program_native::warnEnabled,
    default_gatk_variant_annotation_argument_collection::DefaultGATKVariantAnnotationArgumentCollection as AnnotationArgs,
    failure::HtsResult,
    gatk_tool_native::sequences,
    gatk_variant_context_utils_native::makeGenotypeCall,
    genotype_assignment_method::GenotypeAssignmentMethod,
    genotype_gvcfs_header_native::getVCFAnnotationDescriptionsWithGenotypes,
    genotype_gvcfs_native::makeVariantAnnotations,
    joint_arguments::dbsnp_argument_collection::{DbsnpArgumentCollection, ARGUMENT, DBSNP_LONG_NAME},
    multi_variant_data_source_native::{getMergedIteratorWithStartIntervals, StartIntervals},
    reference_confidence_variant_context_merger_native::ReferenceConfidenceVariantContextMerger,
    reference_context_native::ReferenceContext,
    required_interval_argument_collection::resolveIntervals,
    variant_walker::native::user,
    variant_walker_base_native::{
        enabled, getDefaultToolVCFHeaderLines, internal, run_cli, writerError,
        VariantWalkerBase,
    },
};
use ruhtsjdk::htsjdk::{
    io::{HtsPath, IOPath},
    samtools::SAMSequenceDictionary,
    variant::{
        variantcontext::{
            writer::VariantContextWriter, Allele, GenotypeBuilder, GenotypeLikelihoods,
            GenotypesContext, VariantContext as VC, VariantContextBuilder,
        },
        vcf::{VCFConstants, VCFFileReader, VCFHeader, VCFReader, VCFStandardHeaderLines, VCFUtils},
    },
};
use rupicard_barclay::argparser::command_line_argument_parser::{
    ArgumentSpec as Spec, ParsedArguments,
};
use std::{
    collections::{BTreeSet, HashSet},
    ffi::OsStr,
    path::Path,
    process::ExitCode,
    sync::Arc,
};

const BREAK_BANDS: &str = "break-bands-at-multiples-of";
const FIELDS: &[Spec<'static>] = &[
    Spec::new("output", "O", false, false).required().taggable(),
    Spec::new("convert-to-base-pair-resolution", "", true, false),
    Spec::new(BREAK_BANDS, "", false, false),
    Spec::new("input-is-somatic", "", true, false),
    Spec::new("drop-somatic-filtering-annotations", "", true, false),
    Spec::new("call-genotypes", "", true, false),
    ARGUMENT,
    Spec::new("ignore-variants-starting-outside-interval", "", true, false),
    Spec::new("combine-variants-distance", "", false, false),
    Spec::new("max-variants-per-shard", "", false, false),
    Spec::new("max-distance", "", false, false),
    Spec::new("ref-padding", "", false, false),
    Spec::new("variant", "V", false, true).required().taggable(),
    Spec::new("annotation", "A", false, true),
    Spec::new("annotations-to-exclude", "AX", false, true),
    Spec::new("annotation-group", "G", false, true),
    #[cfg(not(feature = "htsjdk-jni"))]
    Spec::new("flow-order-for-annotations", "", false, true),
    Spec::new("assembly-complexity-reference-mode", "", true, false),
    // CombineGVCFs combines raw MQ. Only finalization consults this flag.
    Spec::new("allow-old-rms-mapping-quality-annotation-data", "", true, false),
    Spec::new("dirichlet-prior-pseudo-count", "", false, false),
    Spec::new("dirichlet-keep-prior-in-count", "", true, false),
    Spec::new("pseudo-count-weight-decay-rate", "", false, false),
    Spec::new("disable-tool-default-annotations", "", true, false),
    Spec::new("enable-all-annotations", "", true, false),
    Spec::new("founder-id", "founder-id", false, true),
    Spec::new("denovo-parent-gq-threshold", "", false, false),
    Spec::new("denovo-depth-threshold", "", false, false),
    Spec::new("reference", "R", false, false)
        .required()
        .taggable(),
];
const DECLARATIONS: &[(&str, Option<&str>)] = &[
    ("output", None),
    ("convert-to-base-pair-resolution", Some("false")),
    (BREAK_BANDS, Some("0")),
    ("input-is-somatic", Some("false")),
    ("drop-somatic-filtering-annotations", Some("false")),
    ("call-genotypes", Some("false")),
    (DBSNP_LONG_NAME, None),
    ("ignore-variants-starting-outside-interval", Some("false")),
    ("combine-variants-distance", Some("0")),
    ("max-distance", Some("2147483647")),
    ("ref-padding", Some("1")),
];

struct CombineGVCFs<'a> {
    reference: &'a mut ReferenceContext,
    dictionary: &'a SAMSequenceDictionary,
    intervals: &'a StartIntervals,
    vcfWriter: &'a mut dyn VariantContextWriter,
    merger: ReferenceConfidenceVariantContextMerger<'a>,
    multipleAtWhichToBreakBands: i32,
    makeGenotypeCalls: bool,
    referenceWindowPadding: i32,
    noCalls: Arc<[Allele]>,
    active: Vec<VC>,
    // For distance-based grouping several open blocks can belong to one
    // sample. Java removes its name as soon as any of those blocks closes.
    // It only repopulates the set after evaluating okayToSkipThisSite.
    samples: Option<HashSet<Option<String>>>,
    prevPos: Option<(String, i32)>,
    refAfterPrevPos: u8,
    seen: bool,
}

/// The active-state tests only need membership. A single incoming sample
/// needs no hash table. Larger groups share one set across all their VCs.
#[derive(Default)]
struct IncomingSamples<'a> {
    first: Option<Option<&'a str>>,
    rest: HashSet<Option<&'a str>>,
}

impl<'a> IncomingSamples<'a> {
    fn insert(&mut self, sample: Option<&'a str>) {
        match self.first {
            None => self.first = Some(sample),
            Some(first) if first != sample => { self.rest.insert(sample); }
            _ => {}
        }
    }

    fn contains(&self, sample: Option<&str>) -> bool {
        self.first == Some(sample) || self.rest.contains(&sample)
    }
}

fn isUnmixedMnpIgnoringNonRef(vc: &VC) -> bool {
    let len = vc.getReference().length();
    len >= 2
        && vc.getAlleles().iter().all(|a| {
            if a.isSymbolic() {
                a == &Allele::NON_REF_ALLELE
            } else {
                a.length() == len
            }
        })
}

impl CombineGVCFs<'_> {
    fn apply(
        &mut self,
        group: &mut Vec<VC>,
        drivers: &[usize],
        names: &[String],
        next: Option<(usize, &VC)>,
    ) -> HtsResult<()> {
        let Some(first) = group.first() else {
            return Ok(());
        };
        self.seen = true;
        let contig = first.getContig();
        let start = first.getStart();
        let groupedFailure = |class: &str, reason: String| {
            let Some((source, current)) = next else {
                return if class == "org.broadinstitute.hellbender.exceptions.UserException$BadInput" {
                    user(reason)
                } else {
                    crate::failure::Failure(3, format!("{class}: {reason}"))
                };
            };
            let record = crate::multi_variant_data_source_native::describe(current, &names[source]);
            crate::failure::Failure(3, format!(
                "org.broadinstitute.hellbender.exceptions.GATKException: Exception thrown at {}:{} {}\nCaused by: {}: {}",
                current.getContig(), current.getStart(), record, class, reason,
            ))
        };
        // MultiVariantWalker evaluates a completed group while visiting the
        // first record of the next group. Errors raised during merging are
        // therefore attributed to that next record. After traversal there is
        // no enclosing apply() to wrap the original UserException.
        let mergeFailure = |failure: crate::failure::Failure| {
            if failure.0 == 2 && next.is_some() {
                groupedFailure("org.broadinstitute.hellbender.exceptions.UserException", failure.1)
            } else if let Some(message) = failure.1.strip_prefix("htsjdk.samtools.util.RuntimeIOException: ") {
                groupedFailure("htsjdk.samtools.util.RuntimeIOException", message.to_owned())
            } else {
                failure
            }
        };
        let padding = self.referenceWindowPadding;
        if padding < 0 {
            return Err(groupedFailure(
                "org.broadinstitute.hellbender.exceptions.GATKException",
                "Reference window starts after the current interval".into(),
            ));
        }
        // makeSpanningReferenceContext expands both ends, then
        // mergeWithNewVCs copies bases starting at window offset one.
        let firstBase = if padding == 1 {
            Some(start)
        } else {
            let left = start.wrapping_sub(padding).max(1);
            let end = group.iter().map(VC::getEnd).max().unwrap_or(start);
            let length = self.dictionary.getSequence(contig)
                .ok_or("Missing sequence in reference")?.getSequenceLength();
            let right = end.wrapping_add(padding).min(length);
            if right < left {
                return Err(groupedFailure("java.lang.IllegalArgumentException", format!(
                    "Invalid interval. Contig:{contig} start:{left} end:{right}",
                )));
            }
            (left < right).then(|| left + 1)
        };
        let mut samples = IncomingSamples::default();
        for (vc, &driver) in group.iter().zip(drivers) {
            if isUnmixedMnpIgnoringNonRef(vc) {
                let reason = format!(
                    "Bad input: Combining gVCFs containing MNPs is not supported. {} contained a MNP at {}:{:3}",
                    names[driver], vc.getContig(), vc.getStart(),
                );
                return Err(groupedFailure(
                    "org.broadinstitute.hellbender.exceptions.UserException$BadInput", reason,
                ));
            }
            for genotype in vc.getGenotypes().iterator().map_err(internal)? {
                samples.insert(genotype.getSampleName());
            }
        }
        if let Some(head) = self.active.first() {
            let chr = head.getContig();
            let last = self
                .prevPos
                .as_ref()
                .filter(|(c, _)| c == chr)
                .map_or(head.getStart(), |(_, p)| *p);
            if chr == contig {
                if start <= last {
                    return Err(groupedFailure("java.lang.IllegalArgumentException", format!(
                        "Invalid interval. Contig:{contig} start:{last} end:{}", start - 1,
                    )));
                }
                self.createIntermediateVariants(contig, last, start - 1).map_err(mergeFailure)?;
            } else {
                let end = self.active.iter().map(VC::getEnd).max().unwrap_or(last);
                self.createIntermediateVariants(&chr.to_owned(), last, end).map_err(mergeFailure)?;
            }
        }
        if start > 1 && !self.okayToSkipThisSite(start, &samples)? {
            let offset = firstBase.ok_or_else(|| groupedFailure(
                "java.lang.ArrayIndexOutOfBoundsException",
                "Index 0 out of bounds for length 0".into(),
            ))?;
            let base = self.reference.getBase(contig, offset)?;
            self.endPreviousStates(contig, start - 1, base, base, Some(&samples)).map_err(mergeFailure)?;
        }
        self.active.append(group);
        if let Some(names) = &mut self.samples {
            for vc in &self.active {
                for g in vc.getGenotypes().iterator().map_err(internal)? {
                    names.insert(g.getSampleName().map(str::to_owned));
                }
            }
        }
        Ok(())
    }

    fn okayToSkipThisSite(&self, start: i32, samples: &IncomingSamples<'_>) -> HtsResult<bool> {
        if !self
            .prevPos
            .as_ref()
            .is_some_and(|(_, pos)| *pos == start - 1)
        {
            return Ok(false);
        }
        if let Some(names) = &self.samples {
            return Ok(!names.iter().any(|name| samples.contains(name.as_deref())));
        }
        for vc in &self.active {
            if vc
                .getGenotypes()
                .iterator()
                .map_err(internal)?
                .any(|g| samples.contains(g.getSampleName()))
            {
                return Ok(false);
            }
        }
        Ok(true)
    }

    fn createIntermediateVariants(&mut self, contig: &str, start: i32, end: i32) -> HtsResult<()> {
        let mut stops = BTreeSet::new();
        for vc in &self.active {
            if vc.getNAlleles() > 2 {
                stops.extend(vc.getStart().max(start)..=vc.getEnd().min(end));
            } else if (start..=end).contains(&vc.getEnd()) {
                stops.insert(vc.getEnd());
            }
        }
        // Merge regular band boundaries with explicit stops lazily. At base
        // resolution even one reference block can span millions of positions.
        let step = i64::from(self.multipleAtWhichToBreakBands);
        let mut block = if step <= 0 {
            i64::MAX
        } else if i64::from(start) <= step {
            step.max(2)
        } else {
            i64::from(start) / step * step
        };
        while block <= i64::from(start) {
            block += step;
        }
        let mut explicit = stops.into_iter().peekable();
        while explicit.peek().is_some() || block <= i64::from(end) {
            let stop = if block <= i64::from(end)
                && explicit.peek().is_none_or(|&s| i64::from(s) >= block - 1)
            {
                let pos = (block - 1) as i32;
                block += step;
                if explicit.peek() == Some(&pos) {
                    explicit.next();
                }
                pos
            } else if let Some(pos) = explicit.next() {
                pos
            } else {
                break;
            };
            if !self.intervals.contains(contig, stop) {
                continue;
            }
            let bases = self
                .reference
                .getBases(contig, stop, stop.saturating_add(1))?;
            let base = *bases.first().ok_or("Missing reference base")?;
            let next = bases.get(1).copied().unwrap_or(0);
            self.endPreviousStates(contig, stop, base, next, None)?;
        }
        Ok(())
    }

    fn endPreviousStates(
        &mut self,
        contig: &str,
        pos: i32,
        base: u8,
        next: u8,
        incoming: Option<&IncomingSamples<'_>>,
    ) -> HtsResult<()> {
        // Java walks the active list backwards. Allele projection and tie
        // resolution in merge depend on this order even for identical starts.
        // Open records are sorted by their start within each contig. The
        // stopped prefix is borrowed for output, then retained in original
        // order as needed. Do not copy an entire gVCF block at every base.
        let mut active = std::mem::take(&mut self.active);
        let count = active.partition_point(|vc| vc.getStart() <= pos || vc.getContig() != contig);
        if count == 0 {
            self.active = active;
            return Ok(());
        }
        let stopped = &mut active[..count];
        stopped.reverse();
        let head = &stopped[0];
        let after = self.prevPos.as_ref().is_none_or(|(chr, p)| {
            if chr == contig {
                pos > *p
            } else {
                self.dictionary.getSequenceIndex(contig)
                    > self.dictionary.getSequenceIndex(chr.as_str())
            }
        });
        if after {
            let chr = head.getContig();
            let merged = if stopped.iter().any(|vc| vc.getNAlleles() > 2) {
                self.merger
                    .merge(
                        stopped,
                        chr,
                        pos,
                        Some(base),
                        false,
                        false,
                        false,
                        &mut |msg| {
                            if warnEnabled() {
                                eprintln!("WARN  ReferenceConfidenceVariantContextMerger - {msg}")
                            }
                        },
                    )?
                    .ok_or("Missing merged variant")?
            } else {
                self.referenceBlockMerge(stopped, pos)?
            };
            self.vcfWriter.add(merged).map_err(writerError)?;
            if let Some((_, previous)) = self.prevPos.as_mut().filter(|(c, _)| c == chr) {
                *previous = pos;
            } else {
                self.prevPos = Some((chr.to_owned(), pos));
            }
            self.refAfterPrevPos = next;
        }
        stopped.reverse();
        let mut keep = 0;
        for i in 0..active.len() {
            let vc = &active[i];
            if i < count
                && (vc.getEnd() == pos
                    || match incoming {
                        Some(samples) => vc
                            .getGenotypes()
                            .iterator()
                            .map_err(internal)?
                            .all(|g| samples.contains(g.getSampleName())),
                        None => false,
                    })
            {
                if let Some(names) = &mut self.samples {
                    for g in vc.getGenotypes().iterator().map_err(internal)? {
                        names.remove(&g.getSampleName().map(str::to_owned));
                    }
                }
                continue;
            }
            if keep != i {
                active.swap(keep, i);
            }
            keep += 1;
        }
        active.truncate(keep);
        self.active = active;
        Ok(())
    }

    fn referenceBlockMerge(&mut self, vcs: &[VC], end: i32) -> HtsResult<VC> {
        let first = &vcs[0];
        let (start, reference) = match &self.prevPos {
            Some((contig, p)) if contig == first.getContig() && first.getStart() <= *p => (
                *p + 1,
                Allele::createByte(self.refAfterPrevPos, true).map_err(internal)?,
            ),
            _ => (first.getStart(), first.getReference().clone()),
        };
        let alleles = vec![reference, Allele::NON_REF_ALLELE];
        let mut genotypes = Vec::with_capacity(vcs.len());
        for vc in vcs {
            for g in vc.getGenotypes().iterator().map_err(internal)? {
                let mut builder = GenotypeBuilder::fromGenotype(g);
                if self.makeGenotypeCalls {
                    let likelihoods = g.getLikelihoods();
                    let gls = likelihoods
                        .as_ref()
                        .map(GenotypeLikelihoods::getAsVector)
                        .transpose()
                        .map_err(internal)?
                        .flatten();
                    let best = gls.map_or(0, |gl| {
                        (1..gl.len()).fold(0, |k, i| if gl[i] > gl[k] { i } else { k })
                    });
                    let gq = if gls.is_some_and(|g| !g.is_empty()) {
                        GenotypeLikelihoods::getGQLog10FromLikelihoods(best as i32, gls)
                            .map_err(internal)?
                    } else {
                        0.0
                    };
                    makeGenotypeCall(
                        &mut builder,
                        GenotypeAssignmentMethod::PREFER_PLS,
                        gls,
                        best,
                        gq,
                        &alleles,
                        g,
                    )?;
                } else {
                    // The no-call allele list is immutable. Never share a
                    // genotype's mutable attributes across output records.
                    let ploidy = g.getPloidy() as usize;
                    if self.noCalls.len() != ploidy {
                        self.noCalls = vec![Allele::NO_CALL; ploidy].into();
                    }
                    builder.shared_alleles(Arc::clone(&self.noCalls));
                }
                genotypes.push(Arc::new(builder.into_genotype()));
            }
        }
        let mut block = VariantContextBuilder::new();
        block
            .source("")
            .chr(first.getContig())
            .start(i64::from(start))
            .stop(i64::from(end))
            .alleles(alleles)
            .genotypes(GenotypesContext::fromGenotypes(genotypes));
        if self.multipleAtWhichToBreakBands != 1 && end != start {
            block.attribute("END", end.to_string());
        }
        block.makeOwned().map_err(internal)
    }

    fn onTraversalSuccess(&mut self) -> HtsResult<()> {
        if let Some(head) = self.active.first() {
            let end = self
                .active
                .iter()
                .map(VC::getEnd)
                .max()
                .unwrap_or(head.getEnd());
            self.createIntermediateVariants(&head.getContig().to_owned(), head.getStart(), end)?;
            if !self.active.is_empty() && warnEnabled() {
                eprintln!("WARN  CombineGVCFs - You have asked for an interval that cuts in the middle of one or more gVCF blocks. Please note that this will cause you to lose records that don't end within your interval.");
            }
        } else if !self.seen && warnEnabled() {
            eprintln!("WARN  CombineGVCFs - Error: The requested interval contained no data in source VCF files");
        }
        Ok(())
    }
}

fn execute(args: &ParsedArguments) -> HtsResult<()> {
    let shardSize = crate::sharding_vcf_writer_native::maxVariantsPerShard(
        args.get("max-variants-per-shard"),
    )?;
    let selection = AnnotationArgs::fromParsed(args);
    crate::gatk_annotation_plugin_native::validateJointArguments(args, &selection)?;
    let grouping = crate::multi_variant_walker_grouped_on_start::Grouping::new(args)?;
    let (annotations, genotypes) = makeVariantAnnotations(
        &selection,
        |_| {},
        |name| user(format!("Unsupported annotation or annotation group for CombineGVCFs: {name}")),
    )?;
    #[cfg(not(feature = "htsjdk-jni"))]
    crate::genotype_gvcfs_native::validateFounders(
        args.values("founder-id"), &annotations, genotypes,
    )?;
    #[cfg(not(feature = "htsjdk-jni"))]
    crate::genotype_gvcfs_native::establishFlowOrder(
        args.values("flow-order-for-annotations"), &annotations, genotypes,
    )?;
    let mut multiple = args
        .get(BREAK_BANDS)
        .map(|s| integer(BREAK_BANDS, s))
        .transpose()?
        .unwrap_or_default();
    if enabled(args, "convert-to-base-pair-resolution", false) {
        multiple = 1;
    }
    let somatic = enabled(args, "input-is-somatic", false);
    #[cfg(feature = "htsjdk-jni")]
    if somatic {
        return Err(user(
            "Combining somatic gVCFs is unsupported in this native path",
        ));
    }
    let dropSomatic = enabled(args, "drop-somatic-filtering-annotations", false);
    let call = enabled(args, "call-genotypes", false);
    let mut reference =
        ReferenceContext::new(Path::new(args.get("reference").ok_or("Missing reference")?))?;
    let dict = reference.getSequenceDictionary()?.clone();
    let dictionary = sequences(&dict)?;
    let dbsnp = DbsnpArgumentCollection::new(args)?;
    if !enabled(args, "disable-sequence-dictionary-validation", false) {
        if let Some(features) = dbsnp.getSequenceDictionary()? {
            crate::sequence_dictionary_utils::validateDictionaries(
                "reference", &dictionary, "features", &features, false,
            )?;
        }
    }
    let specs = args
        .values("intervals")
        .iter()
        .map(String::as_str)
        .collect::<Vec<_>>();
    let limited = !specs.is_empty() || args.has("exclude-intervals");
    let mut readers = Vec::new();
    let mut headers = Vec::new();
    let mut samples = Vec::new();
    let mut paths = HashSet::new();
    let mut names = Vec::new();
    for name in args.values("variant") {
        let input = HtsPath::new(name).map_err(user)?;
        let path = input.toPath().map_err(user)?;
        let absolute = std::path::absolute(path).map_err(user)?;
        if !paths.insert(absolute.clone()) {
            return Err(user(format!(
                "Bad input: Feature inputs must be unique: {}",
                absolute.display()
            )));
        }
        if !path.exists() {
            return Err(user(format!(
                "Couldn't read file file://{}. Error was: It doesn't exist.",
                absolute.display()
            )));
        }
        let mut reader = VCFFileReader::withRequirement(path, false).map_err(user)?;
        if limited && !reader.isQueryable().map_err(user)? {
            return Err(user(format!("Input {} must support random access to enable traversal by intervals. If it's a file, please index it using the bundled tool IndexFeatureFile",path.display())));
        }
        let header = reader.getFileHeader();
        if !enabled(args, "disable-sequence-dictionary-validation", false) {
            if let Some(d) = header.getSequenceDictionary().map_err(user)? {
                crate::sequence_dictionary_utils::validateDictionaries(
                    "reference",
                    &dictionary,
                    "variant",
                    &sequences(&d)?,
                    false,
                )?;
            }
        }
        names.push(absolute.to_string_lossy().into_owned());
        samples.extend_from_slice(header.getGenotypeSamples());
        headers.push(header.clone());
        readers.push(reader);
    }
    samples.sort_by(|a, b| a.encode_utf16().cmp(b.encode_utf16()));
    samples.dedup();
    let ranges = resolveIntervals(&specs, args, &dict)?;
    let intervals = limited.then_some(ranges.as_slice());
    let mut lines = if headers.len() == 1 {
        headers[0].getMetaDataInInputOrder()
    } else {
        VCFUtils::smartMergeHeaders(&mut headers, true).map_err(internal)?
    };
    let inputHeader = VCFHeader::fromMetaData(lines.clone());
    getDefaultToolVCFHeaderLines(&mut lines, args, "CombineGVCFs", DECLARATIONS)?;
    lines.extend(getVCFAnnotationDescriptionsWithGenotypes(&annotations, false, genotypes)?);
    // The merger can derive INFO/DP from sample depths even without Coverage.
    // Only an identical INFO line satisfies the upstream LinkedHashSet.add.
    if !annotations.contains(&crate::variant_annotator_engine_native::InfoFieldAnnotation::Coverage) {
        let depth = VCFStandardHeaderLines::getInfoLine(VCFConstants::DEPTH_KEY).map_err(internal)?;
        if inputHeader.getInfoHeaderLine(VCFConstants::DEPTH_KEY) != Some(depth) {
            lines.push(depth.clone().into());
        }
    }
    // CombineGVCFs declares DB in the header, but its merger only combines
    // raw annotations. It never calls annotateContext on the merged blocks.
    if dbsnp.dbsnp.is_some() {
        lines.push(VCFStandardHeaderLines::getInfoLine("DB").map_err(internal)?.clone().into());
    }
    #[cfg(not(feature = "htsjdk-jni"))]
    if somatic {
        use crate::reference_confidence_variant_context_merger_native::STANDARD_MUTECT_INFO_FIELDS_FOR_FILTERING;
        use crate::gatk_vcf_header_lines_native::getEquivalentFormatHeaderLine;
        lines.push(VCFStandardHeaderLines::getFormatLine(
            ruhtsjdk::htsjdk::variant::vcf::VCFConstants::GENOTYPE_FILTER_KEY,
        ).map_err(internal)?.clone().into());
        if !dropSomatic {
            for &key in STANDARD_MUTECT_INFO_FIELDS_FOR_FILTERING {
                lines.push(getEquivalentFormatHeaderLine(key)?.into());
            }
        }
    }
    let header = VCFHeader::fromMetaDataAndSamples(lines, samples).map_err(internal)?;
    let mut writer =
        VariantWalkerBase::createVCFWriterWithShardLimit(
            args,
            &mut Some(dict.clone()),
            args.get("output").unwrap(),
            shardSize,
        )?;
    let status = writer
        .writeHeader(&header)
        .map_err(writerError)
        .and_then(|_| {
            // Intermediate stops are always bounded. Input starts are
            // filtered only when the user enabled the grouped walker flag.
            let bounds = StartIntervals::new(intervals)?;
            let startsOnly = enabled(args, "ignore-variants-starting-outside-interval", false);
            let mut state = CombineGVCFs {
                reference: &mut reference,
                dictionary: &dict,
                intervals: &bounds,
                vcfWriter: &mut *writer,
                merger: ReferenceConfidenceVariantContextMerger::withGenotypeCalls(
                    &inputHeader,
                    &annotations,
                    call,
                ).withSomaticMerge(somatic, dropSomatic),
                multipleAtWhichToBreakBands: multiple,
                makeGenotypeCalls: call,
                referenceWindowPadding: grouping.referenceWindowPadding,
                noCalls: Arc::from([]),
                active: Vec::new(),
                samples: grouping.spansMultipleStarts().then(HashSet::new),
                prevPos: None,
                refAfterPrevPos: 0,
                seen: false,
            };
            getMergedIteratorWithStartIntervals::<_, true>(
                &mut readers,
                &dict,
                intervals,
                startsOnly.then_some(&bounds),
                |first, last, current| grouping.startsNewGroup(first, last, current),
                |_, record| record,
                |group, drivers, next| state.apply(group, drivers, &names, next),
            )?;
            state.onTraversalSuccess()
        });
    let closed = writer.close().map_err(|err| {
        if shardSize == 0 {
            if let Ok(path) = HtsPath::new(args.get("output").unwrap()) {
                if let Ok(path) = path.toPath() {
                    return internal(crate::sharding_vcf_writer_native::ShardingVCFWriter::fileError(
                        err, path.display().to_string(), true,
                    ));
                }
            }
        }
        internal(err)
    });
    status?;
    closed?;
    for mut reader in readers {
        reader.close().map_err(user)?;
    }
    if let Some(mut source) = dbsnp.dbsnp {
        source.reader.close().map_err(user)?;
    }
    reference.close()
}

pub fn run_os(args: &[impl AsRef<OsStr>]) -> ExitCode {
    run_cli(args, FIELDS, execute)
}
