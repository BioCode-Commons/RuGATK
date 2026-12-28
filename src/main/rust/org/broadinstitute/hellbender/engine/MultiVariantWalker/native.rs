//! MultiVariantWalker for local files, retaining the merged record ordering.
#![allow(non_snake_case)]
use crate::{
    failure::{Failure, HtsResult},
    feature_data_source_native::variant_track::FeatureDataSource,
    feature_interval_iterator_native::append_cause,
    gatk_tool_native::{sequences, InputHeaders},
    multi_variant_data_source_native::{getMergedIteratorFromDataSources, MultiVariantDataSource},
    multi_variant_input_argument_collection::getDrivingVariantPaths,
    queryname_sam::exception,
    reference_context_native::ReferenceContext,
    required_interval_argument_collection::resolveIntervals,
    simple_interval::SimpleInterval,
    variant_walker::native::user,
    variant_walker_base_native::{enabled, internal},
};
use ruhtsjdk::htsjdk::{
    io::{HtsPath, IOPath},
    samtools::SAMSequenceDictionary,
    variant::{
        variantcontext::VariantContext as VC,
        vcf::{VCFFileReader, VCFHeader, VCFReader},
    },
};
use rupicard_barclay::argparser::command_line_argument_parser::ParsedArguments;
use std::collections::HashSet;

pub(crate) struct MultiVariantWalker {
    readers: Vec<VCFFileReader>,
    names: Vec<String>,
    header: VCFHeader,
    ranges: Option<Vec<SimpleInterval>>,
    dictionary: SAMSequenceDictionary,
    mergeOrder: Option<SAMSequenceDictionary>,
}

impl MultiVariantWalker {
    pub(crate) fn new(args: &ParsedArguments, master: &SAMSequenceDictionary) -> HtsResult<Self> {
        let reference = args
            .get("reference")
            .map(HtsPath::new)
            .transpose()
            .map_err(user)?;
        let context = reference
            .as_ref()
            .map(IOPath::toPath)
            .transpose()
            .map_err(user)?
            .map(ReferenceContext::new)
            .transpose()?;
        let inputs = if enabled(args, "disable-sequence-dictionary-validation", false) {
            None
        } else {
            let dictionary = context.as_ref().map(ReferenceContext::getSequenceDictionary).transpose()?;
            Some(InputHeaders::forVariantWalker(Some(master), dictionary)?)
        };
        if let Some(context) = context {
            context.close()?;
        }
        Self::open(args, master, true, inputs, &[])
    }

    // SV callers already own a reference context. It is the reference,
    // not a separately supplied master dictionary.
    pub(crate) fn newWithReference(
        args: &ParsedArguments,
        reference: &SAMSequenceDictionary,
        crossValidation: bool,
    ) -> HtsResult<Self> {
        let validate = !enabled(args, "disable-sequence-dictionary-validation", false);
        let inputs = validate
            .then(|| InputHeaders::forVariantWalker(None, Some(reference)))
            .transpose()?;
        Self::open(args, reference, crossValidation, inputs, &[])
    }

    // The resource inputs are registered before the driving shards. Their
    // dictionaries participate in GATKTool validation, but never in the
    // cross-validation or priority queue of the driving MultiVariantDataSource.
    pub(crate) fn newWithFeatures(
        args: &ParsedArguments,
        master: Option<&SAMSequenceDictionary>,
        reference: &SAMSequenceDictionary,
        reads: Option<(&SAMSequenceDictionary, bool)>,
        resources: &[FeatureDataSource],
    ) -> HtsResult<Self> {
        let inputs = if enabled(args, "disable-sequence-dictionary-validation", false) {
            None
        } else {
            let mut headers = InputHeaders::forVariantWalker(master, Some(reference))?;
            if let Some((dictionary, hasCram)) = reads {
                headers.reads = Some(sequences(dictionary)?);
                headers.has_cram = hasCram;
            }
            Some(headers)
        };
        Self::open(args, master.unwrap_or(reference), true, inputs, resources)
    }

    #[cfg(all(feature = "bwa-index", feature = "gkl-bgzf", not(feature = "htsjdk-jni"), target_os = "linux", target_arch = "x86_64"))]
    pub(crate) fn newWithReads(
        args: &ParsedArguments,
        master: Option<&SAMSequenceDictionary>,
        reference: &SAMSequenceDictionary,
        reads: &SAMSequenceDictionary,
    ) -> HtsResult<Self> {
        let validate = !enabled(args, "disable-sequence-dictionary-validation", false);
        let inputs = validate
            .then(|| InputHeaders::forBamVariantWalker(master, reference, reads, true))
            .transpose()?;
        Self::open(args, master.unwrap_or(reference), true, inputs, &[])
    }

    fn open(
        args: &ParsedArguments,
        master: &SAMSequenceDictionary,
        crossValidation: bool,
        inputs: Option<InputHeaders>,
        resources: &[FeatureDataSource],
    ) -> HtsResult<Self> {
        let validate = inputs.is_some();
        let paths = getDrivingVariantPaths(args);
        let singleSource = paths.len() == 1;
        let limited = !args.values("intervals").is_empty() || !args.values("exclude-intervals").is_empty();
        let indexError = |name: &str| user(format!("Input {name} must support random access to enable traversal by intervals. If it's a file, please index it using the bundled tool IndexFeatureFile"));
        let mut firstUnindexed = None;
        let mut readers = Vec::with_capacity(paths.len());
        let mut headers = Vec::with_capacity(paths.len());
        let mut queryable = Vec::with_capacity(paths.len());
        let mut seenInputs = HashSet::with_capacity(paths.len());
        let mut names = Vec::with_capacity(paths.len());
        for (i, name) in paths.iter().enumerate() {
            let input = HtsPath::new(name).map_err(user)?;
            let path = input.toPath().map_err(user)?;
            let tag = args.tags("variant").get(i).and_then(Option::as_deref);
            // FeatureInput.equals includes raw spelling, tag and tag
            // attributes. Logical names are checked later by getSortedSamples.
            names.push(MultiVariantDataSource::featureName(name, tag, &input, &mut seenInputs)?);
            if !path.try_exists().map_err(user)? {
                return Err(user(format!(
                    "Couldn't read file {}. Error was: It doesn't exist.",
                    input.getURI()
                )));
            }
            let mut reader = VCFFileReader::withRequirement(path, false)
                .map_err(|e| featureReaderError(path, e))?;
            // FeatureDataSource checks block-compressed inputs immediately,
            // including when the caller requested sequential traversal.
            let indexed = reader.isQueryable().map_err(user)?;
            crate::required_interval_argument_collection::checkIndex(
                name, tag.map(crate::variant_walker_base_native::featureTagName), indexed,
            )?;
            if limited && !indexed {
                // Plain VCF inputs need an index only after non-empty
                // intervals have been resolved by MultiVariantWalker.onStartup.
                firstUnindexed.get_or_insert(name.as_str());
            }
            queryable.push(indexed);
            headers.push(reader.getFileHeader().clone());
            readers.push(reader);
        }
        // Open all sources before dictionary cross-validation. A later missing
        // input has priority over a conflict between two earlier headers.
        let mut features = Vec::new();
        let singleDictionary = MultiVariantDataSource::prepareHeaders(
            &names, &mut headers, paths, &queryable, validate && crossValidation,
            |dictionary| {
                if validate {
                    features.push(sequences(dictionary)?);
                }
                Ok(())
            },
        )?;
        let (header, driving) = if singleSource {
            (headers.pop().ok_or("No variant input")?, singleDictionary)
        } else {
            let (header, dictionary) = MultiVariantDataSource::mergedHeader(&names, &mut headers)?;
            (header, Some(dictionary))
        };
        let mut mergeOrder = None;
        let useDriving = driving.as_ref().is_some_and(|d| !MultiVariantDataSource::isIndexDictionary(d));
        let dictionary = if useDriving {
            driving.ok_or("Missing driving dictionary")?
        } else {
            // An index-only dictionary can still control the merge order,
            // while intervals and output indexing use the complete fallback.
            if !singleSource {
                mergeOrder = driving;
            }
            master.clone()
        };
        let ranges = if limited {
            let specs = args
                .values("intervals")
                .iter()
                .map(String::as_str)
                .collect::<Vec<_>>();
            Some(resolveIntervals(&specs, args, &dictionary)?)
        } else {
            None
        };
        if let Some(inputs) = inputs {
            let mut auxiliary = Vec::with_capacity(resources.len());
            for resource in resources {
                if let Some(dict) = resource.getSequenceDictionary()? {
                    auxiliary.push(sequences(&dict)?);
                }
            }
            let refs = auxiliary.iter().chain(&features).map(Vec::as_slice).collect::<Vec<_>>();
            let merged;
            let best = if !useDriving {
                // InputHeaders already holds the master and reference views.
                None
            } else if singleSource {
                refs.last().copied()
            } else {
                merged = sequences(&dictionary)?;
                Some(merged.as_slice())
            };
            inputs.validate_sequence_dictionaries(best, &refs)?;
        }
        // MultiVariantWalker sets traversal bounds after GATKTool.onStartup,
        // so dictionary and interval errors precede this random-access check.
        if let Some(name) = firstUnindexed.filter(|_| ranges.as_ref().is_some_and(|v| !v.is_empty())) {
            return Err(indexError(name));
        }
        Ok(Self {
            readers,
            names,
            header,
            ranges,
            dictionary,
            mergeOrder,
        })
    }
    pub(crate) fn getHeaderForVariants(&self) -> &VCFHeader {
        &self.header
    }
    pub(crate) fn getBestAvailableSequenceDictionary(&self) -> &SAMSequenceDictionary {
        &self.dictionary
    }
    pub(crate) fn getTraversalIntervals(&self) -> &[SimpleInterval] {
        self.ranges.as_deref().unwrap_or_default()
    }
    // The merged metadata header itself carries no samples for multiple
    // sources. GATK maintains a separate sorted set from all source headers.
    pub(crate) fn getSamplesForVariants(&self) -> Vec<String> {
        let mut samples: Vec<_> = self
            .readers
            .iter()
            .flat_map(|reader| reader.getFileHeader().getGenotypeSamples().iter().cloned())
            .collect();
        samples.sort_by(|a, b| a.encode_utf16().cmp(b.encode_utf16()));
        samples.dedup();
        samples
    }
    pub(crate) fn traverseWithSource(
        &mut self,
        mut apply: impl FnMut(usize, VC) -> HtsResult<()>,
    ) -> HtsResult<()> {
        self.traverseDriver(|index, _, vc| apply(index, vc))
    }

    pub(crate) fn traverseWithName(
        &mut self,
        mut apply: impl FnMut(&str, VC) -> HtsResult<()>,
    ) -> HtsResult<()> {
        self.traverseDriver(|index, names, vc| apply(&names[index], vc))
    }

    fn traverseDriver(
        &mut self,
        mut apply: impl FnMut(usize, &[String], VC) -> HtsResult<()>,
    ) -> HtsResult<()> {
        let names = &self.names;
        let (first, additional) = self.readers.split_first_mut()
            .ok_or_else(|| user("One or more CloseableIterators must be provided."))?;
        getMergedIteratorFromDataSources(
            first,
            additional,
            self.mergeOrder.as_ref().unwrap_or(&self.dictionary),
            self.ranges.as_deref().unwrap_or_default(),
            |index, vc| apply(index, names, vc),
        )
    }
    pub(crate) fn traverse(&mut self, mut apply: impl FnMut(VC) -> HtsResult<()>) -> HtsResult<()> {
        self.traverseWithSource(|_, vc| apply(vc))
    }
    // NameAwareCodec supplies the feature tag or absolute path. Install
    // that source only for the exceptional record so successful traversals
    // do not clone variants, rebuild genotypes or parse paths per site.
    #[cold]
    #[track_caller]
    pub(crate) fn traversalFailure(vc: &VC, source: &str, cause: Failure) -> Failure {
        let mut description = ruhtsjdk::htsjdk::variant::variantcontext::VariantContextBuilder::fromVariant(vc);
        description.source(source);
        let text = description.makeOwned()
            .and_then(|v| v.toString())
            .unwrap_or_else(|_| vc.toStringWithoutGenotypes());
        let mut error = exception(
            "org.broadinstitute.hellbender.exceptions.GATKException",
            format!("Exception thrown at {}:{} {text}", vc.getContig(), vc.getStart()),
        );
        error.1.push_str("\nCaused by: ");
        error.1.push_str(&cause.1);
        error
    }

    pub(crate) fn close(self) -> HtsResult<()> {
        for mut reader in self.readers {
            reader.close().map_err(user)?;
        }
        Ok(())
    }
}

/// Once a read-backed walker has initialized its inputs, a single driving
/// VCF needs no dictionary for record ordering. Multiple VCFs may need
/// a separate merge order. Keep the transferred output dictionary inaccessible
/// to the traversal so it cannot accidentally be used after the handoff.
#[cfg(all(feature = "bwa-index", feature = "gkl-bgzf", not(feature = "htsjdk-jni"), target_os = "linux", target_arch = "x86_64"))]
pub(crate) struct ReadTraversal(MultiVariantWalker);

#[cfg(all(feature = "bwa-index", feature = "gkl-bgzf", not(feature = "htsjdk-jni"), target_os = "linux", target_arch = "x86_64"))]
impl ReadTraversal {
    pub(crate) fn new(
        mut walker: MultiVariantWalker, createIndex: bool,
    ) -> (Self, Option<SAMSequenceDictionary>) {
        let dictionary = if walker.readers.len() == 1 || walker.mergeOrder.is_some() {
            let available = std::mem::take(&mut walker.dictionary);
            createIndex.then_some(available)
        } else {
            createIndex.then(|| walker.dictionary.clone())
        };
        (Self(walker), dictionary)
    }

    pub(crate) fn getHeaderForVariants(&self) -> &VCFHeader {
        self.0.getHeaderForVariants()
    }

    pub(crate) fn getTraversalIntervals(&self) -> &[SimpleInterval] {
        self.0.getTraversalIntervals()
    }

    pub(crate) fn close(self) -> HtsResult<()> {
        self.0.close()
    }

    pub(crate) fn traverse(
        &mut self,
        mut apply: impl FnMut(usize, VC) -> HtsResult<()>,
    ) -> HtsResult<()> {
        if self.0.readers.len() != 1 {
            return self.0.traverseWithSource(apply);
        }
        // MultiVariantDataSource uses its source directly for one file. A
        // merge would needlessly look up every contig, reorder failures,
        // and hold all records with a shared start before dispatching any.
        let reader = &mut self.0.readers[0];
        if let Some(ranges) = self.0.ranges.as_deref().filter(|r| !r.is_empty()) {
            // FeatureIntervalIterator.next loads the next novel feature
            // before returning the current one, even across query boundaries.
            let mut next = None;
            for item in crate::feature_interval_iterator_native::queryVariants(reader, ranges) {
                let vc = item.map_err(recordError)?;
                if let Some(current) = next.replace(vc) {
                    apply(0, current)?;
                }
            }
            if let Some(current) = next {
                apply(0, current)?;
            }
            Ok(())
        } else {
            let mut cursor = reader.iterator().map_err(recordError)?;
            let result = cursor.by_ref().try_for_each(|item| apply(0, item.map_err(recordError)?));
            cursor.close();
            result
        }
    }
}

#[cfg(all(feature = "bwa-index", feature = "gkl-bgzf", not(feature = "htsjdk-jni"), target_os = "linux", target_arch = "x86_64"))]
fn recordError(error: std::io::Error) -> crate::failure::Failure {
    crate::feature_interval_iterator_native::recordFailure(&error)
        .unwrap_or_else(|| internal(error))
}

/// FeatureDataSource wraps the codec's source and nested exception on open.
pub(crate) fn featureReaderError(
    path: &std::path::Path,
    e: std::io::Error,
) -> crate::failure::Failure {
    let absolute = std::path::absolute(path).unwrap_or_else(|_| path.to_path_buf());
    let mut err = exception(
        "org.broadinstitute.hellbender.exceptions.GATKException",
        format!(
            "Error initializing feature reader for path {}",
            absolute.display()
        ),
    );
    appendFeatureReaderCause(&absolute, e, &mut err);
    err
}

/// The CLI also reports a Rust source location. Library callers retain the
/// exception and codec cause chain without creating a command-line trace.
pub(crate) fn appendFeatureReaderCause(
    absolute: &std::path::Path,
    mut e: std::io::Error,
    err: &mut crate::failure::Failure,
) {
    // The VCF reader receives a URI. FeatureDataSource reports
    // its own source path for the enclosing feature reader.
    if let Some(cause) = e
        .get_mut()
        .and_then(|e| e.downcast_mut::<ruhtsjdk::htsjdk::tribble::TribbleException>())
    {
        cause.setSource(Some(&absolute.to_string_lossy()));
    }
    append_cause(&mut err.1, &e);
}
