//! MultiVariantWalker for local files, retaining the merged record ordering.
#![allow(non_snake_case)]
use crate::{
    failure::HtsResult,
    gatk_tool_native::sequences,
    multi_variant_data_source_native::getMergedIteratorFromDataSources,
    multi_variant_input_argument_collection::getDrivingVariantPaths,
    queryname_sam::exception,
    reference_context_native::ReferenceContext,
    required_interval_argument_collection::resolveIntervals,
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
        let validate = !enabled(args, "disable-sequence-dictionary-validation", false);
        let limited = args.has("intervals") || args.has("exclude-intervals");
        let mut seen = HashSet::new();
        let mut readers = Vec::new();
        let mut headers = Vec::new();
        let dict = sequences(master)?;
        let reference = context
            .as_ref()
            .map(ReferenceContext::getSequenceDictionary)
            .transpose()?
            .map(sequences)
            .transpose()?;
        for name in getDrivingVariantPaths(args) {
            let input = HtsPath::new(name).map_err(user)?;
            let path = input.toPath().map_err(user)?;
            let absolute = std::path::absolute(path).map_err(user)?;
            if !seen.insert(absolute.clone()) {
                return Err(user(format!(
                    "Bad input: Feature inputs must be unique: {}",
                    absolute.display()
                )));
            }
            if !path.try_exists().map_err(user)? {
                return Err(user(format!(
                    "Couldn't read file {}. Error was: It doesn't exist.",
                    input.getURI()
                )));
            }
            let mut reader = VCFFileReader::withRequirement(path, false)
                .map_err(|e| featureReaderError(path, e))?;
            if limited && !reader.isQueryable().map_err(user)? {
                return Err(user(format!("Input {name} must support random access to enable traversal by intervals. If it's a file, please index it using the bundled tool IndexFeatureFile")));
            }
            let mut header = reader.getFileHeader().clone();
            if let Some(d) = header.getSequenceDictionary().map_err(user)? {
                if validate {
                    let features = sequences(&d)?;
                    validateDictionaries(
                        "master sequence dictionary",
                        &dict,
                        "features",
                        &features,
                        false,
                    )?;
                    if let Some(reference) = &reference {
                        validateDictionaries("reference", reference, "features", &features, false)?;
                    }
                }
                header.setSequenceDictionary(&d).map_err(internal)?;
            }
            headers.push(header);
            readers.push(reader);
        }
        if let Some(context) = context {
            context.close()?;
        }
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

fn append_cause(message: &mut String, e: &(dyn std::error::Error + 'static)) {
    use ruhtsjdk::htsjdk::{tribble::TribbleException, variant::vcf::VCFCodecError};
    if let Some(io) = e.downcast_ref::<std::io::Error>() {
        if let Some(cause) = io.get_ref() {
            return append_cause(message, cause);
        }
    }
    if let Some(tribble) = e.downcast_ref::<TribbleException>() {
        let detail = tribble;
        message.push_str(&format!(
            "\nCaused by: {}: {}",
            detail.getClassName(),
            detail
        ));
    } else if let Some(codec) = e.downcast_ref::<VCFCodecError>() {
        message.push_str(&format!("\nCaused by: {}: {}", codec.className(), codec));
    } else {
        message.push_str(&format!("\nCaused by: {e}"));
    }
    if let Some(cause) = e.source() {
        append_cause(message, cause);
    }
}
