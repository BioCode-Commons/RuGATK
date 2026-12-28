//! Local HaplotypeCaller read input. Each contig owns one query and a fresh
//! pre-filter transformer. Header, opened readers and filter counts are shared.
#![allow(non_snake_case)]
use super::{native_cli::Arguments, native_features::CallerOverlaps};
use crate::{
    assembly_region_argument_collection::AssemblyRegionArgumentCollection,
    assembly_region_walker_native,
    failure::{Failure, HtsResult},
    feature_input::FeatureInput,
    gatk_tool_native::{sequences, InputHeaders},
    haplotype_caller_engine_native::{
        makeStandardHCReadFilters, makeStandardHCReadTransformer,
        DEFAULT_READ_QUALITY_FILTER_THRESHOLD, HaplotypeCallerFeatures,
    },
    multi_interval_local_read_shard_native::MultiIntervalLocalReadShard,
    read_walker_native::{
        filter_options::native::checkResolvedInstances, logFilterSummary,
        read_filter::ReadFilter, sam::withResolvedReadFilters, Predicate, ReadsPathDataSource,
    },
    required_interval_argument_collection::resolveIntervals,
    simple_interval::SimpleInterval,
    variant_walker::native::user,
};
use ruhtsjdk::htsjdk::{
    io::{HtsPath, IOPath},
    samtools::{QueryInterval, SAMFileHeader, SAMRecord, SAMSequenceDictionary},
};
use rupicard_barclay::argparser::command_line_argument_parser::ParsedArguments;
use std::{cell::RefCell, path::{Path, PathBuf}, sync::Arc};

pub(crate) struct ReadFilters<'a>(Vec<Predicate<'a>>);

/// Resolve the plugin arguments before opening any files, but defer setHeader
/// until traversal. The input threshold is independent of the later threshold
/// for genotyping the assembled region.
pub(super) fn validateAndResolvePlugins<'a, T>(
    args: &'a ParsedArguments<'_>,
    afterDescriptor: impl FnOnce() -> HtsResult<T>,
) -> HtsResult<(ReadFilters<'a>, T)> {
    withResolvedReadFilters(
        args,
        makeStandardHCReadFilters(),
        DEFAULT_READ_QUALITY_FILTER_THRESHOLD,
        None,
        afterDescriptor,
    ).map(|(filters, bound)| (ReadFilters(filters), bound))
}

/// Load even when dictionary validation is disabled. In particular, a
/// missing master dictionary must fail before opening the reference.
pub(super) fn masterDictionary(
    args: &ParsedArguments<'_>,
) -> HtsResult<Option<SAMSequenceDictionary>> {
    let key = "sequence-dictionary";
    let Some(raw) = args.get(key) else { return Ok(None); };
    let tag = args.tags(key).first().and_then(Option::as_deref);
    if raw == "null" && tag.is_none() { return Ok(None); }
    crate::reference_utils_native::loadFastaDictionary(raw).map(Some).map_err(|mut err| {
        // ReferenceUtils includes GATKPath.toString in a malformed-dictionary
        // exception. Validated Barclay tags are already in display order.
        if err.1.starts_with("Unknown file is malformed: Could not read sequence dictionary from given fasta file ") {
            if let Some(tag) = tag {
                err.1.push(':');
                err.1.push_str(tag);
            }
        }
        err
    })
}

pub(super) fn referencePath(args: &ParsedArguments<'_>) -> HtsResult<Option<PathBuf>> {
    let path = args.get("reference").ok_or_else(|| {
        Failure(1, "Argument reference was missing: Argument 'reference' is required".into())
    })?;
    // A tagged operand passes through a Barclay surrogate, so even a file
    // spelled "null" denotes a real path in that case.
    if path == "null" && !args.tags("reference").first().is_some_and(Option::is_some) {
        return Ok(None);
    }
    let source = HtsPath::new(path).map_err(user)?;
    Ok(Some(source.toPath().map_err(user)?.to_owned()))
}

fn intervalsSpecified(args: &ParsedArguments<'_>) -> bool {
    !args.values("intervals").is_empty() || !args.values("exclude-intervals").is_empty()
}

pub(super) struct Reads<'a>(RefCell<ReadsPathDataSource<'a>>);

pub(super) fn initializeReads<'a>(
    args: &'a ParsedArguments<'_>,
    referencePath: Option<&Path>,
) -> HtsResult<Reads<'a>> {
    // GATKTool.bamIndexCachingShouldBeEnabled refers to the user's intervals,
    // not the automatic whole-contig queries made by AssemblyRegionWalker.
    let cache = intervalsSpecified(args) && args.get("disable-bam-index-caching") != Some("true");
    let source = ReadsPathDataSource::newWithIndexCaching(args, referencePath, cache)?;
    Ok(Reads(RefCell::new(source)))
}

/// Open features in Java field order. Do not inspect dictionaries yet:
/// the walker must process interval errors before sequence validation.
pub(super) fn initializeFeatures<'a>(
    args: &ParsedArguments<'_>,
    bound: &'a Arguments<'_>,
) -> HtsResult<(Option<&'a HtsPath>, CallerOverlaps, HaplotypeCallerFeatures)> {
    let support = bound.supportVariants.as_ref();
    let mut features = HaplotypeCallerFeatures::openSupportVariants(support)?;
    let opened = (|| {
        let ploidy = bound.hcArgs.indexedPloidyInput()?;
        let mut overlaps = CallerOverlaps::open(args, support)?;
        if let Err(error) = features.addAlleles(support, bound.alleles.as_ref()) {
            let _ = overlaps.close();
            return Err(error);
        }
        Ok((ploidy, overlaps))
    })();
    match opened {
        Ok((ploidy, overlaps)) => Ok((ploidy, overlaps, features)),
        Err(error) => {
            let _ = features.close();
            Err(error)
        }
    }
}

pub(super) struct ReadShards<'r, 'a>(
    Vec<MultiIntervalLocalReadShard<'r, RefCell<ReadsPathDataSource<'a>>>>,
);

/// FeatureManager keys its sources by FeatureInput, including the input
/// path, name and attributes. Consult the full keys only for matching paths.
fn allelesAlreadyRegistered(args: &ParsedArguments<'_>) -> HtsResult<bool> {
    let Some(raw) = args.get("alleles") else {
        return Ok(false);
    };
    if args.get("dbsnp") != Some(raw) && !args.values("comparison").iter().any(|v| v == raw) {
        return Ok(false);
    }
    let tag = args.tags("alleles").first().and_then(Option::as_deref);
    if raw == "null" && tag.is_none() { return Ok(false); }
    CallerOverlaps::containsInput(args, &FeatureInput::from_argument(raw, tag)?)
}

/// The linked map in FeatureManager retains the field declaration order.
/// Opening a feature is a separate operation from looking up its dictionary:
/// index fallback and warnings must occur only when validation is requested.
fn getAllSequenceDictionaries(
    args: &ParsedArguments<'_>,
    ploidyIndex: Option<&HtsPath>,
    overlaps: &CallerOverlaps,
    features: &HaplotypeCallerFeatures,
) -> HtsResult<Vec<Vec<(String, i32)>>> {
    let mut result = Vec::new();
    if let Some(dict) = features.supportVariantsDictionary()? {
        result.push(sequences(&dict)?);
    }
    if let Some(input) = ploidyIndex {
        if let Some(dict) = crate::index_utils_native::createSequenceDictionaryFromFeatureIndex(
            input.toPath().map_err(user)?, input.getURIString(),
        )? {
            result.push(sequences(&dict)?);
        }
    }
    for dict in overlaps.getAllSequenceDictionaries()? {
        result.push(sequences(&dict)?);
    }
    if !allelesAlreadyRegistered(args)? {
        if let Some(dict) = features.allelesDictionary()? {
            result.push(sequences(&dict)?);
        }
    }
    Ok(result)
}

impl<'a> Reads<'a> {
    pub(super) fn getHeader(&self) -> Arc<SAMFileHeader> {
        self.0.borrow().getSharedHeader()
    }

    /// GATKTool gives the master dictionary precedence over the required
    /// reference. AssemblyRegionWalker still uses the reads dictionary for
    /// padding, and for traversal of all contigs when no intervals are given.
    #[allow(clippy::too_many_arguments)]
    pub(super) fn onStartup<'r>(
        &'r self,
        args: &ParsedArguments<'_>,
        reference: Option<&SAMSequenceDictionary>,
        assemblyArgs: &AssemblyRegionArgumentCollection,
        ploidyIndex: Option<&HtsPath>,
        overlaps: &CallerOverlaps,
        features: &HaplotypeCallerFeatures,
        master: Option<&SAMSequenceDictionary>,
    ) -> HtsResult<ReadShards<'r, 'a>> {
        let source = self.0.borrow();
        let dictionary = source.getHeader().getSequenceDictionary();
        let intervals = if intervalsSpecified(args) {
            let specs = args.values("intervals").iter().map(String::as_str).collect::<Vec<_>>();
            Some(resolveIntervals(&specs, args, master.or(reference).unwrap_or(dictionary))?)
        } else {
            None
        };
        if args.get("disable-sequence-dictionary-validation") != Some("true") {
            let dictionaries = getAllSequenceDictionaries(args, ploidyIndex, overlaps, features)?;
            let refs = dictionaries.iter().map(Vec::as_slice).collect::<Vec<_>>();
            // Reuse GATKTool's master/reads/reference and feature check order.
            // HC has no driving VCF; pass None so the master remains first.
            let mut inputs = InputHeaders::forVariantWalker(master, reference)?;
            inputs.reads = Some(sequences(dictionary)?);
            inputs.has_cram = source.has_cram;
            inputs.validate_sequence_dictionaries(None, &refs)?;
        }
        assembly_region_walker_native::onStartup(
            intervals.as_deref(), assemblyArgs, dictionary, &self.0,
        ).map(ReadShards)
    }

    pub(super) fn close(self) -> HtsResult<()> {
        self.0.into_inner().close()
    }
}

impl ReadShards<'_, '_> {
    pub(super) fn traverse(
        self,
        args: &ParsedArguments<'_>,
        header: &Arc<SAMFileHeader>,
        mut readFilters: ReadFilters<'_>,
        transformDRAGENMapQ: bool,
        mut processReadShard: impl FnMut(
            &[SimpleInterval],
            &mut dyn Iterator<Item = HtsResult<SAMRecord>>,
        ) -> HtsResult<()>,
    ) -> HtsResult<()> {
        checkResolvedInstances(args)?;
        let dictionary = header.getSequenceDictionary();
        let mut countedFilter = ReadFilter::fromList(&mut readFilters.0, dictionary)?;
        let mut total = 0u64;
        let warn = args.get("verbosity") != Some("ERROR");
        let mut bounds = Vec::new();
        for shard in self.0 {
            shard.withReads(|source, intervals, padded| {
                // MultiIntervalLocalReadShard has already sorted and merged
                // these spans (including adjacency) on this single contig.
                bounds.clear();
                if let Some(first) = padded.first() {
                    let rank = dictionary.getSequenceIndex(first.getContig());
                    bounds.reserve(padded.len());
                    for span in padded {
                        bounds.push(QueryInterval::new(rank, span.getStart(), span.getEnd())
                            .map_err(user)?);
                    }
                }
                let mut source = source.borrow_mut();
                let mut records = source.iteratorForShard(&bounds)?;
                let mut pre = makeStandardHCReadTransformer();
                let mut warning = |message: &str| {
                    eprintln!("WARN IUPACReadTransformer - {message}");
                };
                let mut loadNextRead = || -> HtsResult<Option<SAMRecord>> {
                    for result in records.by_ref() {
                        let mut read = result?;
                        pre.applyWithWarnings(&mut read, warn, &mut warning)?;
                        total += 1;
                        if countedFilter.test(&read)? {
                            return Ok(Some(read));
                        }
                    }
                    Ok(None)
                };
                // ReadFilteringIterator primes its first result at construction
                // and loads another passing read before post-transforming this
                // one. Keep this ordering for warnings and malformed records.
                let mut nextRead = loadNextRead()?;
                let mut stream = std::iter::from_fn(|| {
                    let mut current = nextRead.take()?;
                    match loadNextRead() {
                        Ok(next) => nextRead = next,
                        Err(error) => return Some(Err(error)),
                    }
                    if transformDRAGENMapQ {
                        if let Err(error) = crate::dragen_mapping_quality_native::applyToRead(&mut current) {
                            return Some(Err(error));
                        }
                    }
                    Some(Ok(current))
                });
                processReadShard(intervals, &mut stream)
            })?;
        }
        if matches!(args.get("verbosity").unwrap_or("INFO"), "INFO" | "DEBUG") {
            logFilterSummary(&readFilters.0, total);
        }
        Ok(())
    }
}
