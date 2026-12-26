//! CombineGVCFs germline traversal. Keep only the open blocks for each
//! sample, and close them at variant positions and requested band boundaries.
#![allow(non_snake_case)]
use crate::{
    apply_bqsr_unique_arguments::integer,
    command_line_program_native::warnEnabled,
    failure::HtsResult,
    gatk_tool_native::sequences,
    gatk_variant_context_utils_native::makeGenotypeCall,
    genotype_assignment_method::GenotypeAssignmentMethod,
    genotype_gvcfs_header_native::getVCFAnnotationDescriptionsWithGenotypes,
    genotype_gvcfs_native::makeVariantAnnotations,
    joint_arguments::dbsnp_argument_collection::{DbsnpArgumentCollection, ARGUMENT, DBSNP_LONG_NAME},
    reference_confidence_variant_context_merger_native::ReferenceConfidenceVariantContextMerger,
    reference_context_native::ReferenceContext,
    required_interval_argument_collection::resolveIntervals,
    simple_interval::SimpleInterval,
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
        vcf::{VCFFileReader, VCFHeader, VCFReader, VCFStandardHeaderLines, VCFUtils},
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
    Spec::new("variant", "V", false, true).required().taggable(),
    Spec::new("annotation", "A", false, true),
    Spec::new("annotations-to-exclude", "AX", false, true),
    Spec::new("annotation-group", "G", false, true),
    Spec::new("disable-tool-default-annotations", "", true, false),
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
    intervals: Option<&'a [SimpleInterval]>,
    vcfWriter: &'a mut dyn VariantContextWriter,
    merger: ReferenceConfidenceVariantContextMerger<'a>,
    multipleAtWhichToBreakBands: i32,
    makeGenotypeCalls: bool,
    noCalls: Arc<[Allele]>,
    active: Vec<VC>,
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
    fn apply(&mut self, group: &mut Vec<VC>) -> HtsResult<()> {
        let Some(first) = group.first() else {
            return Ok(());
        };
        self.seen = true;
        let contig = first.getContig();
        let start = first.getStart();
        let mut samples = IncomingSamples::default();
        for vc in group.iter() {
            if isUnmixedMnpIgnoringNonRef(vc) {
                return Err(user(format!("Bad input: Combining gVCFs containing MNPs is not supported. {} contained a MNP at {}:{:3}",vc.getSource().unwrap_or("null"),vc.getContig(),vc.getStart())));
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
                self.createIntermediateVariants(contig, last, start - 1)?;
            } else {
                let end = self.active.iter().map(VC::getEnd).max().unwrap_or(last);
                self.createIntermediateVariants(&chr.to_owned(), last, end)?;
            }
        }
        if start > 1 && !self.okayToSkipThisSite(start, &samples)? {
            let base = self.reference.getBase(contig, start)?;
            self.endPreviousStates(contig, start - 1, base, base, Some(&samples))?;
        }
        self.active.append(group);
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
            if self.intervals.is_some_and(|ranges| {
                !ranges
                    .iter()
                    .any(|r| r.getContig() == contig && r.getStart() <= stop && r.getEnd() >= stop)
            }) {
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
    let (annotations, alleleDepths) = makeVariantAnnotations(
        args.values("annotation-group"),
        args.values("annotation"),
        args.values("annotations-to-exclude"),
        enabled(args, "disable-tool-default-annotations", false),
        |name| user(format!("Unsupported annotation or annotation group for CombineGVCFs: {name}")),
    )?;
    let mut multiple = args
        .get(BREAK_BANDS)
        .map(|s| integer(BREAK_BANDS, s))
        .transpose()?
        .unwrap_or_default();
    if enabled(args, "convert-to-base-pair-resolution", false) {
        multiple = 1;
    }
    if enabled(args, "input-is-somatic", false) {
        return Err(user(
            "Combining somatic gVCFs is unsupported in this native path",
        ));
    }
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
    lines.extend(getVCFAnnotationDescriptionsWithGenotypes(&annotations, false, alleleDepths)?);
    // CombineGVCFs declares DB in the header, but its merger only combines
    // raw annotations. It never calls annotateContext on the merged blocks.
    if dbsnp.dbsnp.is_some() {
        lines.push(VCFStandardHeaderLines::getInfoLine("DB").map_err(internal)?.clone().into());
    }
    let header = VCFHeader::fromMetaDataAndSamples(lines, samples).map_err(internal)?;
    let mut writer =
        VariantWalkerBase::createVCFWriterWithDictionary(
            args,
            &mut Some(dict.clone()),
            args.get("output").unwrap(),
        )?;
    let status = writer
        .writeHeader(&header)
        .map_err(writerError)
        .and_then(|_| {
            let mut state = CombineGVCFs {
                reference: &mut reference,
                dictionary: &dict,
                intervals,
                vcfWriter: &mut *writer,
                merger: ReferenceConfidenceVariantContextMerger::withGenotypeCalls(
                    &inputHeader,
                    &annotations,
                    call,
                ),
                multipleAtWhichToBreakBands: multiple,
                makeGenotypeCalls: call,
                noCalls: Arc::from([]),
                active: Vec::new(),
                prevPos: None,
                refAfterPrevPos: 0,
                seen: false,
            };
            crate::multi_variant_data_source_native::getMergedIteratorFromDataSources(
                &mut readers,
                &dict,
                intervals,
                enabled(args, "ignore-variants-starting-outside-interval", false),
                |group| state.apply(group),
            )?;
            state.onTraversalSuccess()
        });
    let closed = writer.close().map_err(internal);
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
