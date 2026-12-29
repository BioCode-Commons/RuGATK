//! MultiVariantWalker for local files, retaining the merged record ordering.
#![allow(non_snake_case)]
use crate::{
    failure::{Failure, HtsResult},
    feature_data_source_native::variant_track::FeatureDataSource,
    feature_interval_iterator_native::append_cause,
    gatk_tool_native::{sequences, InputHeaders},
    multi_variant_data_source_native::{
        getMergedIteratorFromDataSources, traverseNamedVariants, MultiVariantDataSource,
    },
    multi_variant_input_argument_collection::{getDrivingVariantPaths, DrivingVariantPaths},
    queryname_sam::exception,
    reference_context_native::ReferenceContext,
    required_interval_argument_collection::{resolveIntervals, ReadIntervalOptions},
    sequence_dictionary_utils::validateDictionaries,
    simple_interval::SimpleInterval,
    variant_walker::native::user,
    variant_walker_base_native::{enabled, internal},
};
use ruhtsjdk::htsjdk::{
    io::{HtsPath, IOPath},
    samtools::{SAMSequenceDictionary, SAMSequenceRecord},
    variant::{
        variantcontext::VariantContext as VC,
        vcf::{VCFFileReader, VCFHeader, VCFReader, VCFUtils},
    },
};
use rupicard_barclay::argparser::command_line_argument_parser::ParsedArguments;
use std::collections::HashSet;

pub(crate) struct MultiVariantWalker {
    readers: Vec<VCFFileReader>,
    names: Vec<String>,
    mergeOrder: Option<SAMSequenceDictionary>,
    header: VCFHeader,
    ranges: Option<Vec<SimpleInterval>>,
    dictionary: SAMSequenceDictionary,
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
        let dict = sequences(master)?;
        let reference = context
            .as_ref()
            .map(ReferenceContext::getSequenceDictionary)
            .transpose()?
            .map(sequences)
            .transpose()?;
        let (readers, names, headers) = Self::openInputs(args, Some(dict), reference, None, None)?;
        if let Some(context) = context {
            context.close()?;
        }
        Self::withInputs(args, master, readers, names, headers)
    }

    #[cfg(all(feature = "bwa-index", feature = "gkl-bgzf", target_os = "linux", target_arch = "x86_64"))]
    pub(crate) fn newWithReads(
        args: &ParsedArguments,
        master: Option<&SAMSequenceDictionary>,
        reference: Option<&SAMSequenceDictionary>,
        reads: &SAMSequenceDictionary,
        has_cram: bool,
        temp: Option<&std::path::Path>,
    ) -> HtsResult<Self> {
        let dict = master.map(sequences).transpose()?;
        let (readers, names, headers) =
            Self::openInputs(args, dict, reference.map(sequences).transpose()?, Some((reads, has_cram)), temp)?;
        Self::withInputs(args, master.or(reference).unwrap_or(reads), readers, names, headers)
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
        Self::openWithFeatures(
            args, DrivingVariantPaths::bind(args)?, master.or(Some(reference)), inputs, resources, true, None,
        )
    }

    // VCFComparator skips driver-to-driver validation. The reference and
    // master still have to be checked against each individual input.
    pub(crate) fn newWithReference(
        args: &ParsedArguments,
        paths: DrivingVariantPaths<'_>,
        master: Option<&SAMSequenceDictionary>,
        reference: Option<&SAMSequenceDictionary>,
        reads: Option<(&SAMSequenceDictionary, bool)>,
        crossValidation: bool,
        intervals: ReadIntervalOptions,
    ) -> HtsResult<Self> {
        let mut inputs = (!enabled(args, "disable-sequence-dictionary-validation", false))
            .then(|| InputHeaders::forVariantWalker(master, reference))
            .transpose()?;
        if let (Some(headers), Some((dictionary, hasCram))) = (&mut inputs, reads) {
            headers.reads = Some(sequences(dictionary)?);
            headers.has_cram = hasCram;
        }
        let fallback = master.or(reference).or_else(|| reads.map(|(dictionary, _)| dictionary));
        Self::openWithFeatures(
            args, paths, fallback, inputs, &[], crossValidation, Some(intervals),
        )
    }

    fn openWithFeatures(
        args: &ParsedArguments,
        bound: DrivingVariantPaths<'_>,
        fallback: Option<&SAMSequenceDictionary>,
        inputs: Option<InputHeaders>,
        resources: &[FeatureDataSource],
        crossValidation: bool,
        intervals: Option<ReadIntervalOptions>,
    ) -> HtsResult<Self> {
        let validate = inputs.is_some();
        let DrivingVariantPaths { raw: paths, sources } = bound;
        let singleSource = paths.len() == 1;
        let limited = !args.values("intervals").is_empty() || !args.values("exclude-intervals").is_empty();
        let indexError = |name: &str| user(format!("Input {name} must support random access to enable traversal by intervals. If it's a file, please index it using the bundled tool IndexFeatureFile"));
        let mut firstUnindexed = None;
        let mut readers = Vec::with_capacity(paths.len());
        let mut headers = Vec::with_capacity(paths.len());
        let mut queryable = Vec::with_capacity(paths.len());
        let mut seenInputs = HashSet::with_capacity(paths.len());
        let mut names = Vec::with_capacity(paths.len());
        for (i, (name, input)) in paths.iter().zip(&sources).enumerate() {
            let path = input.toPath().map_err(crate::gatk_path::inputPathFailure)?;
            let tag = args.tags("variant").get(i).and_then(Option::as_deref);
            // FeatureInput.equals includes raw spelling, tag and tag
            // attributes. Logical names are checked later by getSortedSamples.
            names.push(MultiVariantDataSource::featureName(name, tag, input, &mut seenInputs)?);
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
            &names, &mut headers, &sources, &queryable, validate && crossValidation,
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
        // A dictionary derived from an index is usable when neither a master
        // nor the optional reference provides a more complete dictionary.
        let useDriving = driving.as_ref().is_some_and(|d| {
            fallback.is_none() || !MultiVariantDataSource::isIndexDictionary(d)
        });
        let dictionary = if useDriving {
            driving.ok_or("Missing driving dictionary")?
        } else {
            // An index-only dictionary can still control the merge order,
            // while intervals and output indexing use the complete fallback.
            if !singleSource {
                mergeOrder = driving;
            }
            if fallback.is_none() && limited {
                return Err(user(concat!(
                    "We require a sequence dictionary from a reference, a source of reads, or a source of variants to process intervals.  ",
                    "Since reference and reads files generally contain sequence dictionaries, this error most commonly occurs ",
                    "for VariantWalkers that do not require a reference or reads.  You can fix the problem by passing a reference file with a sequence dictionary ",
                    "via the -R argument or you can run the tool UpdateVCFSequenceDictionary on your vcf."
                )));
            }
            // A single unbounded input without a dictionary never consults
            // the merge order. Multiple inputs require one in mergedHeader.
            fallback.cloned().unwrap_or_default()
        };
        let ranges = if !limited {
            None
        } else if let Some(intervals) = intervals {
            // Resolve the already converted scalar options only after the
            // driving dictionary has been selected. VCF has no unmapped rows.
            Some(intervals.resolve(args, &dictionary)?.0)
        } else {
            let specs = args
                .values("intervals")
                .iter()
                .map(String::as_str)
                .collect::<Vec<_>>();
            Some(resolveIntervals(&specs, args, &dictionary)?)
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

    fn openInputs(
        args: &ParsedArguments,
        dict: Option<Vec<(String, i32)>>,
        reference: Option<Vec<(String, i32)>>,
        reads: Option<(&SAMSequenceDictionary, bool)>,
        temp: Option<&std::path::Path>,
    ) -> HtsResult<(Vec<VCFFileReader>, Vec<String>, Vec<VCFHeader>)> {
        let validate = !enabled(args, "disable-sequence-dictionary-validation", false);
        let limited = args.has("intervals") || args.has("exclude-intervals");
        let mut seen = HashSet::new();
        let mut readers = Vec::new();
        let mut names = Vec::new();
        let mut headers = Vec::new();
        let mut features = Vec::new();
        for (i, name) in getDrivingVariantPaths(args).iter().enumerate() {
            let input = HtsPath::new(name).map_err(user)?;
            let path = input.toPath().map_err(user)?;
            let absolute = std::path::absolute(path).map_err(user)?;
            if !seen.insert(absolute.clone()) {
                return Err(user(format!(
                    "Bad input: Feature inputs must be unique: {}",
                    absolute.display()
                )));
            }
            // Only the first reader initializes the codecs.
            let codecTemp = if readers.is_empty() { temp } else { None };
            crate::feature_manager_native::checkFeatureInput(codecTemp, path, input.getURI())?;
            let mut reader = VCFFileReader::withRequirement(path, false)
                .map_err(|e| featureReaderError(path, e))?;
            if limited && !reader.isQueryable().map_err(user)? {
                return Err(user(format!("Input {name} must support random access to enable traversal by intervals. If it's a file, please index it using the bundled tool IndexFeatureFile")));
            }
            let mut header = reader.getFileHeader().clone();
            if let Some(d) = header.getSequenceDictionary().map_err(user)? {
                if validate {
                    if reads.is_some() {
                        features.push(sequences(&d)?);
                    } else {
                        let features = sequences(&d)?;
                        if let Some(dict) = &dict {
                            validateDictionaries("master sequence dictionary", dict, "features", &features, false)?;
                        }
                        if let Some(reference) = &reference {
                            validateDictionaries("reference", reference, "features", &features, false)?;
                        }
                    }
                }
                header.setSequenceDictionary(&d).map_err(internal)?;
            }
            let tag = args.tags("variant").get(i).and_then(Option::as_deref);
            names.push(tag.map(crate::variant_walker_base_native::featureTagName)
                .or_else(|| input.getURIPath()).unwrap_or(name).to_owned());
            headers.push(header);
            readers.push(reader);
        }
        if let Some((reads, has_cram)) = reads.filter(|_| validate) {
            let headers = crate::gatk_tool_native::InputHeaders::reads_and_features(dict, reference, reads, has_cram)?;
            let dictionaries = features.iter().map(Vec::as_slice).collect::<Vec<_>>();
            headers.validate_sequence_dictionaries(None, &dictionaries)?;
        }
        Ok((readers, names, headers))
    }

    fn withInputs(
        args: &ParsedArguments,
        master: &SAMSequenceDictionary,
        readers: Vec<VCFFileReader>,
        names: Vec<String>,
        mut headers: Vec<VCFHeader>,
    ) -> HtsResult<Self> {
        let limited = args.has("intervals") || args.has("exclude-intervals");
        let header = if headers.len() == 1 {
            headers.pop().ok_or("No variant input")?
        } else {
            VCFHeader::fromMetaData(
                VCFUtils::smartMergeHeaders(&mut headers, true).map_err(internal)?,
            )
        };
        // The driving dictionary controls traversal and the output index.
        // The master dictionary is still used for SV coordinate validation.
        let dictionary = header
            .getSequenceDictionary()
            .map_err(user)?
            .filter(|d| {
                d.getSequences()
                    .iter()
                    .any(|s| s.getSequenceLength() != SAMSequenceRecord::UNKNOWN_SEQUENCE_LENGTH)
            })
            .unwrap_or_else(|| master.clone());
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
        Ok(Self {
            readers,
            names,
            mergeOrder: None,
            header,
            ranges,
            dictionary,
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
    pub(crate) fn drivingNames(&self) -> &[String] {
        &self.names
    }

    /// Test whether the union contains exactly one sample without copying
    /// or sorting the complete sample list.
    pub(crate) fn isSingleSample(&self) -> bool {
        let mut samples = self.readers.iter().flat_map(|r| r.getHeader().getGenotypeSamples());
        samples.next().is_some_and(|first| samples.all(|name| name == first))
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
        crate::multi_variant_data_source_native::getMergedIteratorWithSource(
            &mut self.readers,
            &self.dictionary,
            self.ranges.as_deref(),
            false,
            |index, vc| (index, vc),
            |records| {
                for (index, record) in records.drain(..) {
                    apply(index, record)?;
                }
                Ok(())
            },
        )
    }
    pub(crate) fn traverse(&mut self, mut apply: impl FnMut(VC) -> HtsResult<()>) -> HtsResult<()> {
        getMergedIteratorFromDataSources(
            &mut self.readers,
            &self.dictionary,
            self.ranges.as_deref(),
            false,
            |records| {
                for record in records.drain(..) {
                    apply(record)?;
                }
                Ok(())
            },
        )
    }
    pub(crate) fn traverseWithName(
        &mut self,
        mut apply: impl FnMut(&str, VC) -> HtsResult<()>,
    ) -> HtsResult<()> {
        self.traverseNamedRecords(|_, name, vc| apply(name, vc))
    }

    pub(crate) fn traverseNamedRecords(
        &mut self,
        mut apply: impl FnMut(usize, &str, VC) -> HtsResult<()>,
    ) -> HtsResult<()> {
        let names = &self.names;
        let (first, additional) = self.readers.split_first_mut()
            .ok_or_else(|| user("One or more CloseableIterators must be provided."))?;
        traverseNamedVariants(
            first,
            additional,
            self.mergeOrder.as_ref().unwrap_or(&self.dictionary),
            self.ranges.as_deref().unwrap_or_default(),
            |index, vc| apply(index, &names[index], vc),
        )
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

#[cfg(all(feature = "bwa-index", feature = "gkl-bgzf", target_os = "linux", target_arch = "x86_64"))]
pub(crate) struct ReadTraversal(MultiVariantWalker);

#[cfg(all(feature = "bwa-index", feature = "gkl-bgzf", target_os = "linux", target_arch = "x86_64"))]
impl ReadTraversal {
    pub(crate) fn new(
        mut walker: MultiVariantWalker, createIndex: bool,
    ) -> (Self, Option<SAMSequenceDictionary>) {
        let dictionary = if walker.readers.len() == 1 {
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
                let vc = item.map_err(internal)?;
                if let Some(current) = next.replace(vc) {
                    apply(0, current)?;
                }
            }
            if let Some(current) = next {
                apply(0, current)?;
            }
            Ok(())
        } else {
            let mut cursor = reader.iterator().map_err(internal)?;
            let result = cursor.by_ref().try_for_each(|item| apply(0, item.map_err(internal)?));
            cursor.close();
            result
        }
    }
}
