//! Header-only startup of the joint tools, mirroring GATKTool.onStartup.
//! Feature inputs are opened by the caller after master, reference and reads.
//! All loaded sequences are retained in header order for errors and traversal.
use crate::{
    failure::{Failure, HtsResult},
    joint_arguments::{JointArguments, SourcePath},
    sequence_dictionary_utils::validateDictionaries,
};
use ruhtsjdk::htsjdk::{
    io::{HtsPath, IOPath},
    samtools::{
        reference::ReferenceSequenceFileFactory as Fasta,
        util::{GZIIndex, IOUtil},
        SAMSequenceDictionary, SamFileHeaderMerger, SamReaderFactory, SamReaderFactoryOption,
        SortOrder, ValidationStringency,
    },
};
use std::{fmt::Display, fs::File, path::Path, sync::Arc};

type Dictionary = [(String, i32)];

/// Only the arguments that contribute a dictionary cause the corresponding
/// input to be opened. A disabled check does not change which files are read.
pub struct InputHeaders {
    pub master: Option<Vec<(String, i32)>>,
    pub reference: Option<Vec<(String, i32)>>,
    pub reads: Option<Vec<(String, i32)>>,
    pub has_cram: bool,
    validate: bool,
    genotype: bool,
}

fn input_error(reason: impl Display) -> Failure {
    Failure(2, reason.to_string())
}

fn source(path: SourcePath<'_>) -> HtsResult<HtsPath> {
    HtsPath::new(path.raw).map_err(input_error)
}

fn to_uri(path: &Path) -> HtsResult<String> {
    let raw = path
        .to_str()
        .ok_or_else(|| input_error("Invalid UTF-8 path"))?;
    Ok(HtsPath::new(raw)
        .map_err(input_error)?
        .getURIString()
        .to_owned())
}

pub(crate) fn sequences(dict: &SAMSequenceDictionary) -> HtsResult<Vec<(String, i32)>> {
    dict.getSequences()
        .iter()
        .map(|record| {
            let name = record
                .getSequenceName()
                .ok_or_else(|| input_error("Missing sequence name"))?;
            Ok((name.to_owned(), record.getSequenceLength()))
        })
        .collect()
}

fn load_master_sequence_dictionary(path: SourcePath<'_>) -> HtsResult<Vec<(String, i32)>> {
    let spec = source(path)?;
    let file = File::open(spec.toPath().map_err(input_error)?).map_err(|_| {
        input_error(format!(
            "Couldn't read file {}. Error was: Can't create input stream",
            path.raw
        ))
    })?;
    let dict = Fasta::loadDictionary(file)
        .map_err(input_error)?
        .ok_or_else(|| {
            input_error(format!(
                "Could not read sequence dictionary from given fasta file {}",
                path.raw
            ))
        })?;
    sequences(&dict)
}

// GATKTool.loadMasterSequenceDictionary runs before initializeReference,
// including when --disable-sequence-dictionary-validation was specified.
pub(crate) fn load_master_for_reads(
    args: &rupicard_barclay::argparser::command_line_argument_parser::ParsedArguments<'_>,
) -> HtsResult<Option<SAMSequenceDictionary>> {
    let key = "sequence-dictionary";
    let Some(raw) = crate::queryname_sam::scalarGATKPath(args, key) else {
        return Ok(None);
    };
    crate::reference_utils_native::loadFastaDictionary(raw).map(Some).map_err(|mut err| {
        // Only this malformed-file message uses GATKPath.toString.
        if err.1.starts_with("Unknown file is malformed: Could not read sequence dictionary from given fasta file ") {
            if let Some(tag) = args.tags(key).first().and_then(Option::as_deref) {
                err.1.push(':');
                err.1.push_str(tag);
            }
        }
        err
    })
}

// CachingIndexedFastaSequenceFile.checkFastaPath. Generic FASTA readers also
// support unindexed streams, which the GATK reference source must reject.
fn check_fasta_path(path: &Path) -> HtsResult<()> {
    if !path.exists() {
        return Err(input_error(format!(
            "The specified fasta file ({}) does not exist.",
            to_uri(path)?
        )));
    }
    let index = Fasta::getFastaIndexFileName(path);
    let dict = Fasta::getDefaultDictionaryForReferenceSequence(path).map_err(input_error)?;
    for (kind, companion) in [("index", index), ("dict", dict)] {
        if !companion.exists() {
            return Err(input_error(format!("Fasta {kind} file {} for reference {} does not exist. Please see https://gatk.broadinstitute.org/hc/articles/360035531652-FASTA-Reference-genome-format for help creating it.",to_uri(&companion)?,to_uri(path)?)));
        }
    }
    if IOUtil::isBlockCompressedWithExtension(path, true).map_err(input_error)? {
        let gzi = GZIIndex::resolveIndexNameForBgzipFile(path);
        if !gzi.exists() {
            return Err(input_error(format!("Fasta bgzip index file {} for reference {} does not exist. A gzi index can be created using bgzip.",to_uri(&gzi)?,to_uri(path)?)));
        }
    }
    Ok(())
}

pub(crate) fn initialize_reference(path: &Path) -> HtsResult<Vec<(String, i32)>> {
    with_reference_dictionary(path, sequences)
}

/// Keep the indexed reference's name lookup available while resolving -L and
/// -XL. The caller cannot retain a borrow of the dictionary after close.
pub(crate) fn with_reference_dictionary<T>(
    path: &Path,
    use_dictionary: impl FnOnce(&SAMSequenceDictionary) -> HtsResult<T>,
) -> HtsResult<T> {
    check_fasta_path(path)?;
    let mut reference = Fasta::getReferenceSequenceFile(path).map_err(input_error)?;
    let result = if !reference.isIndexed() {
        Err(Failure(
            3,
            format!(
                "Could not load {} as an indexed fasta despite passing checks before loading.",
                to_uri(path)?
            ),
        ))
    } else {
        reference
            .getSequenceDictionary()
            .ok_or_else(|| input_error("Missing sequence dictionary for indexed reference"))
            .and_then(use_dictionary)
    };
    reference.close().map_err(input_error)?;
    result
}

fn initialize_reads(
    paths: &[HtsPath],
    reference: Option<&Path>,
    has_cram: bool,
    cache_indices: bool,
) -> HtsResult<Vec<(String, i32)>> {
    let mut factory = SamReaderFactory::makeDefault();
    factory.setValidationStringency(ValidationStringency::SILENT);
    if let Some(reference) = reference {
        factory.referenceSequence(reference).map_err(input_error)?;
    } else if has_cram {
        return Err(input_error("A reference file is required when using CRAM files.  A reference is specified with the -R command line argument."));
    }
    if cache_indices {
        factory.enable([SamReaderFactoryOption::CACHE_FILE_BASED_INDEXES]);
    }
    let mut headers = Vec::with_capacity(paths.len());
    for path in paths {
        let header = factory
            .getFileHeaderPath(path.toPath().map_err(input_error)?)
            .map_err(input_error)?;
        if paths.len() == 1 {
            return sequences(header.getSequenceDictionary());
        }
        headers.push(Arc::new(header));
    }
    let merger = createHeaderMerger(headers)?;
    sequences(merger.getMergedHeader().getSequenceDictionary())
}

#[allow(non_snake_case)]
pub(crate) fn createHeaderMerger(
    headers: Vec<Arc<ruhtsjdk::htsjdk::samtools::SAMFileHeader>>,
) -> HtsResult<SamFileHeaderMerger> {
    let mut order = headers
        .first()
        .ok_or_else(|| input_error("No read headers"))?
        .getSortOrder();
    if headers.iter().any(|h| h.getSortOrder() != order) {
        order = SortOrder::unsorted;
    }
    SamFileHeaderMerger::new(order, headers, true).map_err(input_error)
}

pub fn open_input_headers(args: &JointArguments) -> HtsResult<InputHeaders> {
    open_input_headers_with(args, initialize_reference)
}

/// A traversal can keep the reference reader it just opened for validation.
pub(crate) fn open_input_headers_with(
    args: &JointArguments,
    open_reference: impl FnOnce(&Path) -> HtsResult<Vec<(String, i32)>>,
) -> HtsResult<InputHeaders> {
    let master = args
        .master_sequence_dictionary()
        .map(load_master_sequence_dictionary)
        .transpose()?;
    let ref_source = args.reference().map(source).transpose()?;
    let ref_path = ref_source
        .as_ref()
        .map(IOPath::toPath)
        .transpose()
        .map_err(input_error)?;
    let reference = ref_path.map(open_reference).transpose()?;
    if args.tool == "GenotypeGVCFs" && args.read_paths().len() != 0 {
        // VariantLocusWalker constructs lazy ReadsContexts. GenotypeGVCFs
        // never iterates them, but startup still opens each alignment and
        // its optional index, merges the headers and validates dictionaries.
        if args.parsed.get("read-validation-stringency") == Some("null") {
            return Err(Failure(3, "java.lang.IllegalArgumentException: null validationStringency not allowed".into()));
        }
        let reads = crate::read_walker_native::ReadsPathDataSource::new(&args.parsed, ref_path)?;
        return Ok(InputHeaders {
            master,
            reference,
            reads: Some(sequences(reads.getHeader().getSequenceDictionary())?),
            has_cram: reads.has_cram,
            validate: args.perform_sequence_dictionary_validation(),
            genotype: true,
        });
    }
    let paths = args
        .read_paths()
        .map(source)
        .collect::<HtsResult<Vec<_>>>()?;
    let has_cram = paths.iter().any(IOPath::isCram);
    let reads = if paths.is_empty() {
        None
    } else {
        Some(initialize_reads(
            &paths,
            ref_path,
            has_cram,
            !args.values("intervals").is_empty(),
        )?)
    };
    Ok(InputHeaders {
        master,
        reference,
        reads,
        has_cram,
        validate: args.perform_sequence_dictionary_validation(),
        genotype: args.tool == "GenotypeGVCFs",
    })
}

impl InputHeaders {
    /// VariantWalkerBase uses the already-open sources for dictionary
    /// validation. An absent source is distinct from an empty dictionary.
    #[allow(non_snake_case)]
    pub(crate) fn forVariantWalker(
        master: Option<&SAMSequenceDictionary>,
        reference: Option<&SAMSequenceDictionary>,
    ) -> HtsResult<Self> {
        Ok(Self {
            master: master.map(sequences).transpose()?,
            reference: reference.map(sequences).transpose()?,
            reads: None,
            has_cram: false,
            validate: true,
            genotype: true,
        })
    }

    /// Reuse dictionaries already opened by read-backed variant walkers.
    pub(crate) fn reads_and_features(
        master: Option<Vec<(String, i32)>>,
        reference: Option<Vec<(String, i32)>>,
        reads: &SAMSequenceDictionary,
        has_cram: bool,
    ) -> HtsResult<Self> {
        Ok(Self { master, reference, reads: Some(sequences(reads)?), has_cram,
            validate: true, genotype: true })
    }

    #[cfg(feature = "preview-file-tools")]
    pub(crate) fn validate_feature_headers(
        master: Option<&SAMSequenceDictionary>,
        reference: Option<&SAMSequenceDictionary>,
        reads: Option<&SAMSequenceDictionary>,
        has_cram: bool,
        features: &[&SAMSequenceDictionary],
    ) -> HtsResult<()> {
        let headers = Self {
            master: master.map(sequences).transpose()?,
            reference: reference.map(sequences).transpose()?,
            reads: reads.map(sequences).transpose()?,
            has_cram,
            validate: true,
            genotype: false,
        };
        let contigs = features.iter().map(|d| sequences(d)).collect::<HtsResult<Vec<_>>>()?;
        let dictionaries = contigs.iter().map(Vec::as_slice).collect::<Vec<_>>();
        headers.validate_sequence_dictionaries(None, &dictionaries)
    }

    /// Keep the canonical names available for mapping interval indices into
    /// each input dictionary after the usual compatibility checks.
    pub(crate) fn for_reads(
        master: Option<&SAMSequenceDictionary>,
        reference: Option<Vec<(String, i32)>>,
        reads: &SAMSequenceDictionary,
        has_cram: bool,
    ) -> HtsResult<Self> {
        Ok(Self {
            master: master.map(sequences).transpose()?,
            reference,
            reads: Some(sequences(reads)?),
            has_cram,
            validate: true,
            genotype: false,
        })
    }

    pub(crate) fn validate_read_headers(
        master: Option<&SAMSequenceDictionary>,
        reference: Option<Vec<(String, i32)>>,
        reads: &SAMSequenceDictionary,
        has_cram: bool,
    ) -> HtsResult<()> {
        Self::for_reads(master, reference, reads, has_cram)?
            .validate_sequence_dictionaries(None, &[])
    }

    /// The caller supplies the merged header for GenomicsDBImport, or the
    /// driving variant header for GenotypeGVCFs. A dictionary synthesized from
    /// an index has only unknown lengths and is a last resort for a walker.
    pub fn best_available<'a>(
        &'a self,
        driving: Option<&'a Dictionary>,
        features: &[&'a Dictionary],
    ) -> Option<&'a Dictionary> {
        let ordinary = self
            .master
            .as_deref()
            .or(self.reference.as_deref())
            .or(self.reads.as_deref())
            .or(match features {
                [only] => Some(*only),
                _ => None,
            });
        if self.genotype && driving.is_some_and(|d| d.iter().all(|(_, length)| *length == 0)) {
            ordinary.or(driving)
        } else {
            driving.or(ordinary)
        }
    }

    /// Match the original check order, including which incompatibility wins
    /// when several dictionaries disagree. CRAM requires reference supersets.
    pub fn validate_sequence_dictionaries(
        &self,
        driving: Option<&Dictionary>,
        features: &[&Dictionary],
    ) -> HtsResult<()> {
        if !self.validate {
            return Ok(());
        }
        let reference = self.reference.as_deref();
        let reads = self.reads.as_deref();
        if let Some(master) = self.master.as_deref() {
            if let Some(reads) = reads {
                validateDictionaries(
                    "master sequence dictionary",
                    master,
                    "reads",
                    reads,
                    self.has_cram,
                )?;
            }
            if let Some(reference) = reference {
                validateDictionaries(
                    "master sequence dictionary",
                    master,
                    "reference",
                    reference,
                    self.has_cram,
                )?;
            }
            for feature in features {
                validateDictionaries(
                    "master sequence dictionary",
                    master,
                    "features",
                    feature,
                    false,
                )?;
            }
        }
        if let (Some(reference), Some(reads)) = (reference, reads) {
            validateDictionaries("reference", reference, "reads", reads, self.has_cram)?;
        }
        let best = self.best_available(driving, features);
        for feature in features {
            if let Some(reference) = reference {
                validateDictionaries("reference", reference, "features", feature, false)?;
            }
            if let Some(reads) = reads {
                validateDictionaries("reads", reads, "features", feature, false)?;
            }
            if let Some(best) = best {
                validateDictionaries("best available", best, "features", feature, false)?;
            }
        }
        Ok(())
    }
}

pub fn validate_input_headers(
    args: &JointArguments,
    driving: Option<&Dictionary>,
    features: &[&Dictionary],
) -> HtsResult<()> {
    open_input_headers(args)?.validate_sequence_dictionaries(driving, features)
}
