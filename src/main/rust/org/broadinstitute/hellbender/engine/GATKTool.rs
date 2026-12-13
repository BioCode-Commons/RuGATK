//! Local read-only initialization used by PrintReadsHeader.
#![allow(non_snake_case)]
use crate::print_reads_header::Options;
use crate::read_walker::source::jni_source::ReadsPathDataSource;
use crate::reference_types::{dictionary, pending, Failure, HtsResult as Result};
use crate::sequence_dictionary_validation_argument_collection::SequenceDictionaryValidationArgumentCollection;
use crate::{cached_reference, reference_utils, sequence_dictionary_utils};
use jni::{objects::JObject, JNIEnv};
const READER_FACTORY: &str = "htsjdk/samtools/SamReaderFactory";

pub(crate) struct GATKTool<'j> {
    reads: ReadsPathDataSource<'j>,
}
impl<'j> GATKTool<'j> {
    pub(crate) fn onStartup(env: &mut JNIEnv<'j>, options: &Options) -> Result<Self> {
        let master = Self::loadMasterSequenceDictionary(env, options)?;
        let reference = {
            use crate::java_stack_trace::{CallerScope, Site};
            let _startup = CallerScope::enter(&[Site::new(
                "org.broadinstitute.hellbender.engine.GATKTool",
                "onStartup",
                "GATKTool.java",
                738,
            )]);
            Self::initializeReference(env, &options.referenceArguments)?
        };
        let (tool, cram) =
            Self::initializeReads(env, options, reference.as_ref().map(|(path, _)| path))?;
        let validated = (|| -> Result<()> {
            if reference.is_none() && master.is_none() && !options.intervals.intervalsSpecified() {
                return Ok(());
            }
            let header = tool.getHeaderForReads(env)?;
            let reads = dictionary(env, &header)?;
            let ref_dict = reference.as_ref().map(|(_, d)| d);
            let best = master.as_ref().or(ref_dict).unwrap_or(&reads);
            Self::initializeIntervals(env, options, best)?;
            if options
                .sequence_dictionary_validation_arguments
                .performSequenceDictionaryValidation()
            {
                if let Some(master) = master.as_ref() {
                    validateDictionaryObjects(
                        env,
                        "master sequence dictionary",
                        master,
                        "reads",
                        &reads,
                        cram,
                    )?;
                    if let Some(reference) = ref_dict {
                        validateDictionaryObjects(
                            env,
                            "master sequence dictionary",
                            master,
                            "reference",
                            reference,
                            cram,
                        )?;
                    }
                }
                if let Some(reference) = ref_dict {
                    Self::validateSequenceDictionaries(env, reference, &reads, cram)?;
                }
            }
            Ok(())
        })()
        .map_err(|e| pending(env, e));
        if let Err(error) = validated {
            let _ = tool.close(env);
            return Err(error);
        }
        Ok(tool)
    }
    pub(crate) fn initializeProgressMeter(
        seconds: f64,
        label: &str,
    ) -> Result<crate::progress_meter::ProgressMeter> {
        use crate::java_stack_trace::Site;
        const CLASS: &str = "org.broadinstitute.hellbender.engine.GATKTool";
        let mut meter = crate::progress_meter::ProgressMeter::with_disabled(seconds, false)
            .map_err(|e| {
                Site::new(CLASS, "initializeProgressMeter", "GATKTool.java", 763).native(e)
            })?;
        meter.setRecordLabel(label).map_err(|e| {
            Site::new(CLASS, "initializeProgressMeter", "GATKTool.java", 764).native(e)
        })?;
        Ok(meter)
    }
    fn initializeReference(
        env: &mut JNIEnv<'j>,
        arguments: &impl crate::reference_input_argument_collection::ReferenceInputArgumentCollection,
    ) -> crate::reference_types::HtsResult<Option<(JObject<'j>, JObject<'j>)>> {
        use crate::java_stack_trace::{CallerScope, Site};
        use crate::reference_types::{dictionary, Failure};
        use jni::objects::JValue;
        const REFERENCE_FACTORY: &str = "htsjdk/samtools/reference/ReferenceSequenceFileFactory";
        let reference_path = |env: &mut JNIEnv<'j>| {
            arguments.getReferencePath(env).map_err(|error| {
                let mut frames = vec![Site::new(
                    "org.broadinstitute.hellbender.engine.GATKTool",
                    "initializeReference",
                    "GATKTool.java",
                    455,
                )];
                frames.extend(CallerScope::frames());
                crate::java_stack_trace::diagnostic(env, error, &frames)
            })
        };
        if reference_path(env)?.is_none() {
            return Ok(None);
        }
        let path = reference_path(env)?.expect("optional reference is present");
        if let Some(message) = cached_reference::checkFastaPath(env, &path)? {
            return Err(Failure(2, message));
        }
        let reader = env
            .call_static_method(
                REFERENCE_FACTORY,
                "getReferenceSequenceFile",
                "(Ljava/nio/file/Path;ZZ)Lhtsjdk/samtools/reference/ReferenceSequenceFile;",
                &[(&path).into(), JValue::Bool(1), JValue::Bool(1)],
            )?
            .l()?;
        if !env.call_method(&reader, "isIndexed", "()Z", &[])?.z()? {
            return Err(Failure(3, "Could not open an indexed reference".into()));
        }
        let dictionary = dictionary(env, &reader)?;
        env.call_method(reader, "close", "()V", &[])?;
        Ok(Some((path, dictionary)))
    }

    fn loadMasterSequenceDictionary(
        env: &mut JNIEnv<'j>,
        options: &Options,
    ) -> Result<Option<JObject<'j>>> {
        options
            .master
            .as_deref()
            .map(|p| reference_utils::loadFastaDictionary(env, p))
            .transpose()
    }
    fn initializeIntervals(env: &mut JNIEnv, options: &Options, best: &JObject) -> Result<()> {
        if options.intervals.intervalsSpecified() {
            options.intervals.getTraversalParameters(env, best)?;
        }
        Ok(())
    }
    fn initializeReads(
        env: &mut JNIEnv<'j>,
        options: &Options,
        reference: Option<&JObject>,
    ) -> Result<(Self, bool)> {
        use crate::read_input_argument_collection::{elements, ReadInputArgumentCollection};
        let specifiers = options.readArguments.getReadPathSpecifiers(env)?;
        let specs = elements(env, &specifiers)?;
        let cram = Self::hasCramInput(env, &specs)?;
        if cram && reference.is_none() {
            return Err(Failure(
                2,
                "A reference file is required when using CRAM files.  A reference is specified with the -R command line argument.".into(),
            ));
        }
        let factory = Self::makeSamReaderFactory(env, options, reference)?;
        let diagnostic = |env: &mut JNIEnv, e| {
            let mut frames = vec![crate::java_stack_trace::Site::new(
                "org.broadinstitute.hellbender.engine.GATKTool",
                "initializeReads",
                "GATKTool.java",
                468,
            )];
            frames.push(crate::java_stack_trace::Site::new(
                "org.broadinstitute.hellbender.engine.GATKTool",
                "onStartup",
                "GATKTool.java",
                740,
            ));
            frames.extend(crate::java_stack_trace::CallerScope::frames());
            crate::java_stack_trace::diagnostic(env, e, &frames)
        };
        let read_paths = options
            .readArguments
            .getReadPaths(env)
            .map_err(|e| diagnostic(env, e))?;
        let inputs = elements(env, &read_paths)?;
        let indices = options
            .readArguments
            .getReadIndexPaths(env)
            .map_err(|e| diagnostic(env, e))?
            .map(|s| elements(env, &s))
            .transpose()?
            .unwrap_or_default();
        Ok((
            Self {
                reads: ReadsPathDataSource::new(
                    env,
                    &inputs,
                    &factory,
                    &indices,
                    options.cloud_data.unwrap_or(40),
                    options.cloud_index.unwrap_or(-1),
                )?,
            },
            cram,
        ))
    }
    fn bamIndexCachingShouldBeEnabled(options: &Options) -> bool {
        options.intervals.intervalsSpecified()
            && !options.disable_bam_index_caching.unwrap_or(false)
    }
    fn hasCramInput(env: &mut JNIEnv, inputs: &[JObject]) -> Result<bool> {
        for input in inputs {
            if env.call_method(input, "isCram", "()Z", &[])?.z()? {
                return Ok(true);
            }
        }
        Ok(false)
    }
    fn makeSamReaderFactory(
        env: &mut JNIEnv<'j>,
        options: &Options,
        reference: Option<&JObject>,
    ) -> Result<JObject<'j>> {
        let factory = env
            .call_static_method(
                READER_FACTORY,
                "makeDefault",
                "()Lhtsjdk/samtools/SamReaderFactory;",
                &[],
            )?
            .l()?;
        use crate::read_input_argument_collection::ReadInputArgumentCollection;
        let stringency = options.readArguments.getReadValidationStringency(env)?;
        env.call_method(
            &factory,
            "validationStringency",
            "(Lhtsjdk/samtools/ValidationStringency;)Lhtsjdk/samtools/SamReaderFactory;",
            &[(&stringency).into()],
        )?;
        if let Some(path) = reference {
            env.call_method(
                &factory,
                "referenceSequence",
                "(Ljava/nio/file/Path;)Lhtsjdk/samtools/SamReaderFactory;",
                &[path.into()],
            )?;
        }
        if Self::bamIndexCachingShouldBeEnabled(options) {
            let class = "htsjdk/samtools/SamReaderFactory$Option";
            let option = env
                .get_static_field(
                    class,
                    "CACHE_FILE_BASED_INDEXES",
                    "Lhtsjdk/samtools/SamReaderFactory$Option;",
                )?
                .l()?;
            let array = env.new_object_array(1, class, &option)?;
            env.call_method(
                &factory,
                "enable",
                "([Lhtsjdk/samtools/SamReaderFactory$Option;)Lhtsjdk/samtools/SamReaderFactory;",
                &[(&array).into()],
            )?;
        }
        Ok(factory)
    }
    fn validateSequenceDictionaries(
        env: &mut JNIEnv,
        reference: &JObject,
        reads: &JObject,
        cram: bool,
    ) -> Result<()> {
        if cram {
            validateDictionaryObjects(env, "reference", reference, "reads", reads, true)
        } else {
            validateDictionaryObjects(env, "reference", reference, "reads", reads, false)
        }
    }
    pub(crate) fn getHeaderForReads(&self, env: &mut JNIEnv<'j>) -> Result<JObject<'j>> {
        self.reads.getHeader(env)
    }
    pub(crate) fn close(self, env: &mut JNIEnv) -> Result<()> {
        self.reads.close(env)
    }
}

use crate::command_line_program::{Argument, Cardinality};

#[allow(non_upper_case_globals)]
pub(crate) const masterSequenceDictionaryFilename:Argument=Argument {name:"sequence-dictionary",short:"",kind:"GATKPath",cardinality:Cardinality::Optional,doc:"Use the given sequence dictionary as the master/canonical sequence dictionary.  Must be a .dict file."};

#[allow(non_upper_case_globals)]
pub(crate) const disableBamIndexCaching:Argument=Argument {name:"disable-bam-index-caching",short:"DBIC",kind:"Boolean",cardinality:Cardinality::Bool,doc:"If true, don't cache bam indexes, this will reduce memory requirements but may harm performance if many intervals are specified.  Caching is automatically disabled if there are no intervals specified."};

#[allow(non_upper_case_globals)]
pub(crate) const createOutputBamIndex: Argument = Argument {
    name: "create-output-bam-index",
    short: "OBI",
    kind: "Boolean",
    cardinality: Cardinality::BoolTrue,
    doc: "If true, create a BAM/CRAM index when writing a coordinate-sorted BAM/CRAM file.",
};

#[allow(non_upper_case_globals)]
pub(crate) const createOutputBamMD5: Argument = Argument {
    name: "create-output-bam-md5",
    short: "OBM",
    kind: "Boolean",
    cardinality: Cardinality::Bool,
    doc: "If true, create a MD5 digest for any BAM/SAM/CRAM file created",
};

#[allow(non_upper_case_globals)]
pub(crate) const outputCramVersion:Argument=Argument {name:"output-cram-version",short:"",kind:"String",cardinality:Cardinality::CramVersion,doc:"The CRAM version ('3.0' or '3.1') to write for CRAM output. Ignored for BAM/SAM output. Note that CRAM 3.1 (the default) cannot be read by tools that only support CRAM 3.0."};

#[allow(non_upper_case_globals)]
pub(crate) const createOutputVariantIndex: Argument = Argument {
    name: "create-output-variant-index",
    short: "OVI",
    kind: "Boolean",
    cardinality: Cardinality::BoolTrue,
    doc: "If true, create a VCF index when writing a coordinate-sorted VCF file.",
};

#[allow(non_upper_case_globals)]
pub(crate) const createOutputVariantMD5: Argument = Argument {
    name: "create-output-variant-md5",
    short: "OVM",
    kind: "Boolean",
    cardinality: Cardinality::Bool,
    doc: "If true, create a a MD5 digest any VCF file created.",
};

#[allow(non_upper_case_globals)]
pub(crate) const maxVariantsPerShard:Argument=Argument {name:"max-variants-per-shard",short:"",kind:"Integer",cardinality:Cardinality::Zero,doc:"If non-zero, partitions VCF output into shards, each containing up to the given number of records."};

#[allow(non_upper_case_globals)]
pub(crate) const lenientVCFProcessing: Argument = Argument {
    name: "lenient",
    short: "LE",
    kind: "Boolean",
    cardinality: Cardinality::Bool,
    doc: "Lenient processing of VCF files",
};

#[allow(non_upper_case_globals)]
pub(crate) const addOutputSAMProgramRecord: Argument = Argument {
    name: "add-output-sam-program-record",
    short: "add-output-sam-program-record",
    kind: "Boolean",
    cardinality: Cardinality::BoolTrue,
    doc: "If true, adds a PG tag to created SAM/BAM/CRAM files.",
};

#[allow(non_upper_case_globals)]
pub(crate) const addOutputVCFCommandLine: Argument = Argument {
    name: "add-output-vcf-command-line",
    short: "add-output-vcf-command-line",
    kind: "Boolean",
    cardinality: Cardinality::BoolTrue,
    doc: "If true, adds a command line header line to created VCF files.",
};

#[allow(non_upper_case_globals)]
pub(crate) const outputSitesOnlyVCFs: Argument = Argument {
    name: "sites-only-vcf-output",
    short: "",
    kind: "Boolean",
    cardinality: Cardinality::Bool,
    doc: "If true, don't emit genotype fields when writing vcf file output.",
};

/// GATKTool writer settings are populated during parsing. PrintReadsHeader
/// calls getHeaderForReads and SAMTextHeaderCodec directly, so no writer uses them.
pub(crate) struct WriterArguments {
    pub(crate) createOutputBamIndex: bool,
    pub(crate) createOutputBamMD5: bool,
    pub(crate) outputCramVersion: Option<String>,
    pub(crate) createOutputVariantIndex: bool,
    pub(crate) createOutputVariantMD5: bool,
    pub(crate) maxVariantsPerShard: i32,
    pub(crate) lenientVCFProcessing: bool,
    pub(crate) addOutputSAMProgramRecord: bool,
    pub(crate) addOutputVCFCommandLine: bool,
    pub(crate) outputSitesOnlyVCFs: bool,
}
impl Default for WriterArguments {
    fn default() -> Self {
        Self {
            createOutputBamIndex: true,
            createOutputBamMD5: false,
            outputCramVersion: Some("3.1".into()),
            createOutputVariantIndex: true,
            createOutputVariantMD5: false,
            maxVariantsPerShard: 0,
            lenientVCFProcessing: false,
            addOutputSAMProgramRecord: true,
            addOutputVCFCommandLine: true,
            outputSitesOnlyVCFs: false,
        }
    }
}

#[allow(non_upper_case_globals)]
pub(crate) const secondsBetweenProgressUpdates: Argument = Argument {
    name: "seconds-between-progress-updates",
    short: "seconds-between-progress-updates",
    kind: "Double",
    cardinality: Cardinality::TenSeconds,
    doc: "Output traversal statistics every time this many seconds elapse",
};

#[allow(non_upper_case_globals)]
pub(crate) const cloudPrefetchBuffer: Argument = Argument {
    name: "cloud-prefetch-buffer",
    short: "CPB",
    kind: "Integer",
    doc: "Size of the cloud-only prefetch buffer (in MB; 0 to disable).",
    cardinality: Cardinality::ReleaseDefault("40"),
};

#[allow(non_upper_case_globals)]
pub(crate) const cloudIndexPrefetchBuffer:Argument=Argument{ name:"cloud-index-prefetch-buffer", short:"CIPB", kind:"Integer", doc:"Size of the cloud-only prefetch buffer (in MB; 0 to disable). Defaults to cloudPrefetchBuffer if unset.", cardinality:Cardinality::ReleaseDefault("-1") };

// Adapt HTSJDK dictionary objects to the representation shared with variant validation.
#[allow(non_snake_case)]
fn validateDictionaryObjects(
    env: &mut JNIEnv,
    name1: &str,
    first: &JObject,
    name2: &str,
    second: &JObject,
    superset: bool,
) -> Result<()> {
    sequence_dictionary_utils::validateDictionaries(
        name1,
        &crate::reference_types::get_sequences(env, first)?,
        name2,
        &crate::reference_types::get_sequences(env, second)?,
        superset,
    )
}
