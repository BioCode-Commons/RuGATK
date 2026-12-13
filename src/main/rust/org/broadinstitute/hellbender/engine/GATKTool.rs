//! Shared GATKTool initialization and read-output services.
#![allow(non_snake_case)]
use self::cli::Options;
use crate::read_walker::source::jni_source::ReadsPathDataSource;
use crate::reference_types::{dictionary, pending, Failure, HtsResult as Result};
use crate::sequence_dictionary_validation_argument_collection::SequenceDictionaryValidationArgumentCollection;
use crate::{cached_reference, reference_utils, sequence_dictionary_utils};
use jni::{objects::JObject, JNIEnv};
const READER_FACTORY: &str = "htsjdk/samtools/SamReaderFactory";

pub(crate) type TraversalBounds = (Vec<(String, i32, i32)>, bool);
pub(crate) struct ReadSourceArguments<'a> {
    pub(crate) inputs: &'a [String],
    pub(crate) indices: &'a [String],
    pub(crate) stringency: Option<&'a str>,
    pub(crate) cache_indices: bool,
    pub(crate) cloud_data: i32,
    pub(crate) cloud_index: i32,
}
pub(crate) struct GATKTool<'j> {
    pub(crate) bounds: Option<TraversalBounds>,
    pub(crate) reads: ReadsPathDataSource<'j>,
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
        let (mut tool, cram) = {
            use crate::java_stack_trace::{CallerScope,Site};
            let _startup=CallerScope::enter(&[Site::new("org.broadinstitute.hellbender.engine.GATKTool","onStartup","GATKTool.java",740)]);
            Self::initializeReads(env,options,reference.as_ref().map(|(path,_)|path))?
        };
        let validated = (|| -> Result<()> {
            if reference.is_none() && master.is_none() && !options.intervals.intervalsSpecified() {
                return Ok(());
            }
            let header = tool.getHeaderForReads(env)?;
            let reads = dictionary(env, &header)?;
            let ref_dict = reference.as_ref().map(|(_, d)| d);
            let best = master.as_ref().or(ref_dict).unwrap_or(&reads);
            if options.intervals.intervalsSpecified() {
                let (locs, unmapped) = options.intervals.getTraversalParameters(env, best)?;
                let seq = crate::reference_types::get_sequences(env, best)?;
                tool.bounds = Some((
                    locs.iter()
                        .map(|v| (seq[v.index as usize].0.clone(), v.start, v.stop))
                        .collect(),
                    *unmapped,
                ));
            }
            if options.sequence_dictionary_validation_arguments.performSequenceDictionaryValidation() {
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
    pub(crate) fn onStartupWithOptionalReads(
        env: &mut JNIEnv<'j>,
        options: &Options,
        required_reference: &impl crate::reference_input_argument_collection::ReferenceInputArgumentCollection,
    ) -> Result<Option<Self>> {
        if !options.inputs.is_empty() {
            return Self::onStartup(env, options).map(Some);
        }
        let master = Self::loadMasterSequenceDictionary(env, options)?;
        let (_, reference) = Self::initializeReference(env, required_reference)?
            .ok_or_else(|| Failure(3, "Missing required reference".into()))?;
        if options.intervals.intervalsSpecified() {
            options.intervals.getTraversalParameters(env, master.as_ref().unwrap_or(&reference))?;
        }
        if options.sequence_dictionary_validation_arguments.performSequenceDictionaryValidation() {
            if let Some(master) = master.as_ref() {
                validateDictionaryObjects(env, "master sequence dictionary", master, "reference", &reference, false)?;
            }
        }
        Ok(None)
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
    fn initializeReads(
        env: &mut JNIEnv<'j>,
        options: &Options,
        reference: Option<&JObject>,
    ) -> Result<(Self, bool)> {
        Self::initializeReadArguments(env, &options.readArguments, Self::bamIndexCachingShouldBeEnabled(options), (options.cloud_data.unwrap_or(40), options.cloud_index.unwrap_or(-1)), reference)
    }
    pub(crate) fn initializeVariantReads(env: &mut JNIEnv<'j>, options: &ReadSourceArguments, reference: Option<&JObject>) -> Result<(Self,bool)> {
        let mut reads=crate::required_read_input_argument_collection::RequiredReadInputArgumentCollection::new(env)?;
        reads.set_read_files(env,options.inputs,&[])?;
        reads.common.set_read_indices(env,options.indices,&[])?;
        reads.common.set_validation_stringency(env,options.stringency)?;
        Self::initializeReadArguments(env,&reads,options.cache_indices,(options.cloud_data,options.cloud_index),reference)
    }
    fn initializeReadArguments(env:&mut JNIEnv<'j>, reads:&crate::required_read_input_argument_collection::RequiredReadInputArgumentCollection,cache_indices:bool,cloud:(i32,i32),reference:Option<&JObject>) -> Result<(Self,bool)> {
        use crate::read_input_argument_collection::{elements,ReadInputArgumentCollection};
        let specifiers = reads.getReadPathSpecifiers(env)?;
        let specs = elements(env, &specifiers)?;
        let cram = Self::hasCramInput(env, &specs)?;
        if cram && reference.is_none() {
            return Err(Failure(
                2,
                "A reference file is required when using CRAM files.  A reference is specified with the -R command line argument.".into(),
            ));
        }
        let factory = Self::makeSamReaderFactory(env, reads, cache_indices, reference)?;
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
        let read_paths = reads
            .getReadPaths(env)
            .map_err(|e| diagnostic(env, e))?;
        let inputs = elements(env, &read_paths)?;
        let indices = reads
            .getReadIndexPaths(env)
            .map_err(|e| diagnostic(env, e))?
            .map(|s| elements(env, &s))
            .transpose()?
            .unwrap_or_default();
        use crate::java_stack_trace::{CallerScope, Site};
        let _initialize = CallerScope::enter(&[Site::new(
            "org.broadinstitute.hellbender.engine.GATKTool",
            "initializeReads",
            "GATKTool.java",
            469,
        )]);
        Ok((
            Self {
                bounds: None,
                reads: ReadsPathDataSource::new(
                    env,
                    &inputs,
                    &factory,
                    &indices,
                    cloud.0,
                    cloud.1,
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
        reads: &crate::required_read_input_argument_collection::RequiredReadInputArgumentCollection,
        cache_indices:bool,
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
        let stringency = reads.getReadValidationStringency(env)?;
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
        if cache_indices {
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
pub(crate) fn validateDictionaryObjects(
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

/// Shared read-tool startup and GATK argument declarations.
pub(crate) mod cli {
    use crate::command_line_program::{Argument, Cardinality};
    use crate::gatk_tool::GATKTool;
    #[derive(Clone, Copy, PartialEq, Eq)]
    pub(crate) enum ReadTool {
        Header,
        CountReads,
        CountBases,
    }
    impl ReadTool {
        pub(crate) fn name(self) -> &'static str {
            match self {
                Self::Header => "PrintReadsHeader",
                Self::CountReads => "CountReads",
                Self::CountBases => "CountBases",
            }
        }
        fn counts(self) -> bool {
            matches!(self, Self::CountReads | Self::CountBases)
        }
        fn default_filter(self) -> &'static str {
            "WellformedReadFilter"
        }
        fn summary(self) -> &'static str {
            match self {
                Self::Header => {
                    "Prints the header from the input SAM/BAM/CRAM file to a textual output file"
                }
                Self::CountReads => crate::count_reads::SUMMARY,
                Self::CountBases => crate::count_bases::SUMMARY,
            }
        }
    }
    use crate::reference_types::{pending, Failure, HtsResult as Result};
    use jni::JNIEnv;
    use std::process::ExitCode;
    #[allow(non_snake_case)]
    fn requiresReads() -> bool {
        true
    }

    #[allow(non_snake_case)]
    pub(crate) struct Options {
        pub(crate) inputs: Vec<String>,
        pub(crate) readArguments: crate::required_read_input_argument_collection::RequiredReadInputArgumentCollection,
        pub(crate) referenceArguments: crate::optional_reference_input_argument_collection::OptionalReferenceInputArgumentCollection,
        pub(crate) verbosity: Option<String>,
        pub(crate) cloud_data: Option<i32>,
        pub(crate) cloud_index: Option<i32>,
        pub(crate) retries: Option<i32>,
        pub(crate) payer: Option<String>,

        pub(crate) tmp_dir: Option<String>,
        pub(crate) quiet: bool,
        pub(crate) seconds_between_updates: Option<f64>,
        pub(crate) writers: crate::gatk_tool::WriterArguments,
        pub(crate) read_filters:
            crate::read_walker::filter_options::header::GATKReadFilterPluginDescriptor,
        pub(crate) use_jdk_inflater: Option<bool>,
        pub(crate) use_jdk_deflater: Option<bool>,
        pub(crate) disable_bam_index_caching: Option<bool>,
        pub(crate) sequence_dictionary_validation_arguments: crate::sequence_dictionary_validation_argument_collection::StandardValidationCollection,
        pub(crate) output: Option<String>,
        pub(crate) intervals: crate::interval_argument_collection::IntervalArgumentCollection,
        pub(crate) master: Option<String>,
    }
    fn bad_enum(field: &Argument, v: &str, options: &str) -> Failure {
        Failure(1,format!("Argument {} has a bad value: {v}. '{v}' is not a valid value for {}. Allowed values are {options}",field.name,field.kind))
    }
    impl Options {
        pub(crate) fn parse(
            env: &mut JNIEnv,
            fields: &[Argument],
            config: &crate::gatk_config::GATKConfig,
            read_tool: Option<ReadTool>,
            values: Vec<(&Argument, Vec<String>)>,
            path_tags: std::collections::BTreeMap<&'static str,Vec<Option<String>>>,
            enabled: &mut Option<Vec<String>>,
        ) -> Result<Self> {
            let mut opt = Self {
                verbosity: Some("INFO".to_owned()),
                cloud_data: Some(config.cloudPrefetchBuffer()),
                cloud_index: Some(config.cloudIndexPrefetchBuffer()),
                retries: Some(config.gcsMaxRetries()),
                payer: Some(config.gcsProjectForRequesterPays().to_owned()),
                readArguments: crate::required_read_input_argument_collection::RequiredReadInputArgumentCollection::new(env)?,
                referenceArguments: Default::default(), inputs: Vec::new(),
                tmp_dir: None, quiet: false, seconds_between_updates: None, writers: Default::default(), read_filters: Default::default(),
                use_jdk_inflater: None,use_jdk_deflater: None,disable_bam_index_caching: None,
                sequence_dictionary_validation_arguments: Default::default(),output:None,intervals:Default::default(),master:None
            };
            opt.intervals.use_walker_logger = true;
            opt.read_filters.tool_default = Some(read_tool.map_or("WellformedReadFilter", ReadTool::default_filter));
            opt.read_filters.discovered = config.discoveredReadFilters();
            opt.writers.createOutputBamIndex = config.createOutputBamIndex();
            opt.writers.outputCramVersion = Some(config.outputCramVersion().to_owned());
            for (field, values) in values {
                let tags=path_tags.get(field.name).map(Vec::as_slice).unwrap_or(&[]);
                match field.name {
                    "input" => {opt.readArguments.set_read_files(env,&values,tags)?;opt.inputs=values;continue;}
                    "read-index" => {opt.readArguments.common.set_read_indices(env,&values,tags)?;continue;}
                    "reference" => {
                        opt.referenceArguments=crate::optional_reference_input_argument_collection::OptionalReferenceInputArgumentCollection::with_tag(env,values.first().map(String::as_str),tags.first().and_then(Option::as_deref))?;
                        continue;
                    }
                    _ => {}
                }
                crate::command_line_program::validateGATKPaths(env, field, &values)?;
                if let Cardinality::ReadFilter(meta) = field.cardinality {
                    opt.read_filters
                        .setArgumentValues(env, field, meta, values)?;
                    continue;
                }
                let val = values.first().map(String::as_str);
                let boolean = val.is_some_and(|v| v.eq_ignore_ascii_case("true"));
                match field.name {
                    "seconds-between-progress-updates" => {
                        let v = val.unwrap_or("null");
                        let raw = env.new_string(v)?;
                        match env.call_static_method(
                            "java/lang/Double",
                            "parseDouble",
                            "(Ljava/lang/String;)D",
                            &[(&raw).into()],
                        ) {
                            Ok(n) => opt.seconds_between_updates = Some(n.d()?),
                            Err(e) => {
                                if env.exception_check()? {
                                    let ex = env.exception_occurred()?;
                                    env.exception_clear()?;
                                    if env.is_instance_of(&ex, "java/lang/NumberFormatException")? {
                                        return Err(Failure(1,format!("Argument {} has a bad value: {v}. Failure constructing 'Double' from the string '{v}'.",field.name)));
                                    }
                                    env.throw(ex)?;
                                }
                                return Err(e.into());
                            }
                        }
                    }
                    "QUIET" => opt.quiet = boolean,
                    "tmp-dir" => opt.tmp_dir = val.map(str::to_owned),
                    "output" => opt.output = val.map(str::to_owned),
                    "sequence-dictionary" => opt.master = val.map(str::to_owned),
                    "intervals" => opt.intervals.intervalStrings = values,
                    "exclude-intervals" => opt.intervals.excludeIntervalStrings = values,
                    "disable-bam-index-caching" => opt.disable_bam_index_caching = Some(boolean),
                    "disable-sequence-dictionary-validation" => {
                        opt.sequence_dictionary_validation_arguments.disableSequenceDictionaryValidation = boolean
                    }
                    "use-jdk-deflater" => opt.use_jdk_deflater = Some(boolean),
                    "use-jdk-inflater" => opt.use_jdk_inflater = Some(boolean),
                    "gatk-config-file" => {}
                    "verbosity" => {
                        opt.verbosity =
                            crate::command_line_program::verbosityValue(env, field, val)?
                    }
                    "read-validation-stringency" => {
                        if val.is_some_and(|v| !matches!(v, "SILENT" | "LENIENT" | "STRICT")) {
                            let cls = env.find_class("htsjdk/samtools/ValidationStringency")?;
                            let opts = env
                                .call_static_method(
                                    "org/broadinstitute/barclay/argparser/ArgumentDefinition",
                                    "getEnumOptions",
                                    "(Ljava/lang/Class;)Ljava/lang/String;",
                                    &[(&cls).into()],
                                )?
                                .l()?;
                            return Err(bad_enum(
                                field,
                                val.unwrap(),
                                &crate::reference_types::text(env, &opts, "toString")?,
                            ));
                        }
                        opt.readArguments.common.set_validation_stringency(env,val)?;
                    }
                    "interval-set-rule" => {
                        opt.intervals.intervalSetRule = val
                            .map(|v| {
                                v.parse().map_err(|_| {
                                    bad_enum(field, v, "Possible values: {UNION, INTERSECTION} ")
                                })
                            })
                            .transpose()?
                    }
                    "interval-merging-rule" => {
                        opt.intervals.intervalMergingRule = val
                            .map(|v| {
                                v.parse().map_err(|_| {
                                    bad_enum(field, v, "Possible values: {ALL, OVERLAPPING_ONLY} ")
                                })
                            })
                            .transpose()?
                    }
                    "interval-padding" => {
                        opt.intervals.intervalPadding =
                            Some(crate::command_line_program::integerValue(env, field, val)?)
                    }
                    "interval-exclusion-padding" => {
                        opt.intervals.intervalExclusionPadding =
                            Some(crate::command_line_program::integerValue(env, field, val)?)
                    }
                    "create-output-bam-index" => opt.writers.createOutputBamIndex = boolean,
                    "create-output-bam-md5" => opt.writers.createOutputBamMD5 = boolean,
                    "output-cram-version" => opt.writers.outputCramVersion = val.map(str::to_owned),
                    "create-output-variant-index" => opt.writers.createOutputVariantIndex = boolean,
                    "create-output-variant-md5" => opt.writers.createOutputVariantMD5 = boolean,
                    "cloud-prefetch-buffer" => {
                        opt.cloud_data =
                            Some(crate::command_line_program::integerValue(env, field, val)?)
                    }
                    "cloud-index-prefetch-buffer" => {
                        opt.cloud_index =
                            Some(crate::command_line_program::integerValue(env, field, val)?)
                    }
                    "gcs-max-retries" => {
                        opt.retries =
                            Some(crate::command_line_program::integerValue(env, field, val)?)
                    }
                    "gcs-project-for-requester-pays" => opt.payer = val.map(str::to_owned),
                    "max-variants-per-shard" => {
                        opt.writers.maxVariantsPerShard = {
                            let n = crate::command_line_program::integerValue(env, field, val)?;
                            if n < 0 {
                                return Err(Failure(
                                    1,
                                    format!(
                                        "Argument {} has a bad value: {n}. minimum allowed value 0",
                                        field.name
                                    ),
                                ));
                            }
                            n
                        }
                    }
                    "lenient" => opt.writers.lenientVCFProcessing = boolean,
                    "add-output-sam-program-record" => {
                        opt.writers.addOutputSAMProgramRecord = boolean
                    }
                    "add-output-vcf-command-line" => opt.writers.addOutputVCFCommandLine = boolean,
                    "sites-only-vcf-output" => opt.writers.outputSitesOnlyVCFs = boolean,
                    other => return Err(Failure(3, format!("Missing binding for {other}"))),
                }
            }
            opt.read_filters.validatePluginArgumentValues(env, fields)?;
            *enabled = Some(opt.read_filters.allowed());
            if !read_tool.is_some_and(ReadTool::counts) && opt.output.is_none() {
                return Err(Failure(
                    1,
                    "Argument output was missing: Argument 'output' is required".into(),
                ));
            }
            if read_tool.is_some() && requiresReads() && opt.inputs.is_empty() {
                return Err(Failure(
                    1,
                    "Argument input was missing: Argument 'input' is required".into(),
                ));
            }
            opt.read_filters.validateValues(fields)?;
            Ok(opt)
        }
    }
    fn usage(
        env: &mut JNIEnv,
        tool: ReadTool,
        config: &crate::gatk_config::GATKConfig,
        enabled: Option<&[String]>,
        fields: &[Argument],
    ) -> Result<String> {
        crate::command_line_program::getUsage(
            env,
            tool.name(),
            tool.summary(),
            config,
            fields,
            enabled,
        )
        .map_err(|e| pending(env, e))
    }
    pub(crate) fn execute_in_jvm(
        tool: ReadTool,
        args: Vec<String>,
        env: &mut JNIEnv,
    ) -> Result<()> {
        let config = crate::config_factory::initializeConfigurationsFromCommandLineArgs(env, &args)
            .map_err(|e| {
                if e.0 == 2 {
                    Failure(
                        2,
                        crate::command_line_program::printDecoratedUserException(&e.1),
                    )
                } else {
                    e
                }
            })?;
        if args
            .iter()
            .any(|a| matches!(a.as_str(), "-version" | "--version"))
        {
            println!("The Genome Analysis Toolkit (GATK) v4.7.0.0\nHTSJDK Version: 5.0.0\nPicard Version: 3.5.0");
            return Ok(());
        }
        crate::logging_utils::initialize(env)?;
        crate::read_walker::filter_options::header::checkPluginConstructors(
            config.read_filter_packages(),
        )?;
        let discovered = config.discoveredReadFilters();
        let mut fields = ARGUMENTS
            .iter()
            .copied()
            .filter(|arg| match arg.cardinality {
                Cardinality::ReadFilter(ref m) => m.owner.is_none_or(|p| discovered.contains(&p)),
                _ => true,
            })
            .collect::<Vec<_>>();
        if tool != ReadTool::Header {
            if let Some(f) = fields.iter_mut().find(|f| f.name == "output") {
                if tool.counts() {
                    f.doc = "Optional output file";
                    f.cardinality = Cardinality::Optional;
                } else {
                    f.doc = "Write output to this file";
                }
            }
        }
        let parsed = crate::command_line_program::parseArgs(env,&fields,&args);
        use crate::command_line_program::ParsedArguments;
        let mut enabled = None;
        let options = match parsed {
            Ok(ParsedArguments::Help) => {
                eprint!("{}", usage(env, tool, &config, None, &fields)?);
                println!("Tool returned:\n0");
                return Ok(());
            }
            Ok(ParsedArguments::Version) => {
                eprintln!("Version:4.7.0.0");
                println!("Tool returned:\n0");
                return Ok(());
            }
            Ok(ParsedArguments::Values(v,tags)) => {
                Options::parse(env, &fields, &config, Some(tool), v, tags, &mut enabled)
            }
            Err(e) => Err(e),
        };
        let options = match options {
            Ok(o) => o,
            Err(Failure(1, message)) => {
                eprintln!(
                    "{}",
                    usage(env, tool, &config, enabled.as_deref(), &fields)?
                );
                return Err(Failure(
                    1,
                    crate::command_line_program::printDecoratedUserException(&message),
                ));
            }
            Err(e) => return Err(e),
        };
        let class = "org.broadinstitute.hellbender.cmdline.CommandLineProgram";
        let _args = crate::java_stack_trace::CallerScope::enter(&[
            crate::java_stack_trace::Site::new(
                class,
                "instanceMain",
                "CommandLineProgram.java",
                222,
            ),
            crate::java_stack_trace::Site::new(
                class,
                "instanceMainPostParseArgs",
                "CommandLineProgram.java",
                203,
            ),
        ]);
        let result = (|| -> Result<()> {
            let start = crate::command_line_program::now(env)?;
            let verbosity = options.verbosity.as_deref().unwrap_or("");
            crate::logging_utils::setLoggingLevel(env, verbosity)?;
            crate::command_line_program::instanceMainPostParseArgs(
                env,
                &format!("org.broadinstitute.hellbender.tools.{}", tool.name()),
                options.tmp_dir.as_deref(),
                options.use_jdk_deflater.unwrap_or(false),
                options.use_jdk_inflater.unwrap_or(false),
            )?;
            let retries = options.retries.unwrap_or(20);
            crate::bucket_utils::setGlobalNIODefaultOptions(
                env,
                retries,
                options.payer.as_deref(),
            )?;
            use crate::command_line_program::{printCompletion, printStartupMessage, toolInfo};
            let owner = format!("org.broadinstitute.hellbender.tools.{}", tool.name());
            if !options.quiet {
                if let Err(e) = printStartupMessage(
                    env,
                    &owner,
                    &start,
                    retries,
                    options.payer.as_deref(),
                    verbosity,
                    &config,
                ) {
                    if env.exception_check()? {
                        let cause = env.exception_occurred()?;
                        env.exception_clear()?;
                        if !env.is_instance_of(&cause, "java/lang/Exception")? {
                            env.throw(cause)?;
                            return Err(e);
                        }
                    } else {
                        return Err(e);
                    }
                }
            }
            let mut engine = None;
            let mut count_result = None;
            let execution = (|| -> Result<()> {
                toolInfo(env, &owner, "Initializing engine")?;
                let mut meter = {
                    use crate::java_stack_trace::{CallerScope, Site};
                    let _run = CallerScope::enter(&[Site::new(
                        class,
                        "runTool",
                        "CommandLineProgram.java",
                        148,
                    )]);
                    let _walker = (tool != ReadTool::Header).then(|| {
                        CallerScope::enter(&[Site::new(
                            "org.broadinstitute.hellbender.engine.ReadWalker",
                            "onStartup",
                            "ReadWalker.java",
                            51,
                        )])
                    });
                    engine = Some(GATKTool::onStartup(env, &options)?);
                    let _start = CallerScope::enter(&[Site::new(
                        "org.broadinstitute.hellbender.engine.GATKTool",
                        "onStartup",
                        "GATKTool.java",
                        756,
                    )]);
                    let label = if tool != ReadTool::Header {
                        "reads"
                    } else {
                        crate::progress_meter::ProgressMeter::DEFAULT_RECORD_LABEL
                    };
                    GATKTool::initializeProgressMeter(
                        options.seconds_between_updates.unwrap_or(
                            crate::progress_meter::ProgressMeter::DEFAULT_SECONDS_BETWEEN_UPDATES,
                        ),
                        label,
                    )
                    .map_err(|e| {
                        crate::java_stack_trace::diagnostic(env, e, &CallerScope::frames())
                    })?
                };
                if tool != ReadTool::Header {
                    let active = engine.as_ref().expect("initialized");
                    if active.bounds.is_some() {
                        active.reads.setTraversalBounds(env, &options.inputs)?;
                    }
                }
                let _run = crate::java_stack_trace::CallerScope::enter(&[
                    crate::java_stack_trace::Site::new(
                        class,
                        "runTool",
                        "CommandLineProgram.java",
                        150,
                    ),
                ]);
                toolInfo(env, &owner, "Done initializing engine")?;
                let active = engine.as_ref().expect("initialized");
                match tool {
                    ReadTool::CountReads | ReadTool::CountBases => {
                        let mut count = 0_i64;
                        let header = active.getHeaderForReads(env)?;
                        meter.start(env)?;
                        let traversal = {
                            let _work = crate::java_stack_trace::CallerScope::enter(&[
                                crate::java_stack_trace::Site::new(
                                    "org.broadinstitute.hellbender.engine.GATKTool",
                                    "doWork",
                                    "GATKTool.java",
                                    1126,
                                ),
                            ]);
                            let apply = if tool == ReadTool::CountReads {
                                crate::count_reads::apply
                            } else {
                                crate::count_bases::apply
                            };
                            crate::read_walker::traverse(
                                env,
                                active,
                                &options,
                                &header,
                                &owner,
                                &mut meter,
                                |read| {
                                    count = count.wrapping_add(apply(read)?);
                                    Ok(())
                                },
                            )
                        };
                        traversal?;
                        meter.stop(env)?;
                        if tool == ReadTool::CountReads {
                            crate::count_reads::onTraversalSuccess(
                                env,
                                options.output.as_deref(),
                                count,
                            )?;
                        } else {
                            crate::count_bases::onTraversalSuccess(
                                env,
                                options.output.as_deref(),
                                count,
                            )?;
                        }
                        count_result = Some(count);
                        return Ok(());
                    }
                    ReadTool::Header => {}
                }
                meter.start(env)?;
                let path = options.output.as_deref().expect("validated output");
                crate::print_reads_header::traverse(
                    env,
                    engine.as_ref().expect("initialized"),
                    path,
                )?;
                toolInfo(
                    env,
                    &owner,
                    &format!("Successfully wrote reads header to destination: {path}"),
                )?;
                meter.stop(env)
            })()
            .map_err(|e| pending(env, e));
            let shutdown = toolInfo(env, &owner, "Shutting down engine");
            let closed = engine.map_or(Ok(()), |v| v.close(env));
            let done = if options.quiet {
                Ok(())
            } else {
                printCompletion(env, &owner, &start)
            };
            execution.and(shutdown).and(closed).and(done)?;
            if let Some(count) = count_result {
                println!("Tool returned:\n{count}");
            }
            Ok(())
        })();
        if let Err(Failure(1, _)) = &result {
            eprintln!("{}", usage(env, tool, &config, enabled.as_deref(), &fields)?);
        }
        result.map_err(|e| {
            let Failure(status, message) = pending(env, e);
            if status == 1 || status == 2 {
                Failure(
                    status,
                    crate::command_line_program::printDecoratedUserException(&message),
                )
            } else {
                let message = if tool != ReadTool::Header {
                    message
                        .strip_prefix("Java exception was thrown: ")
                        .unwrap_or(&message)
                        .to_owned()
                } else {
                    message
                };
                Failure(status, message)
            }
        })
    }
    pub(crate) fn run_with_args(tool: ReadTool, args: &[impl AsRef<std::ffi::OsStr>]) -> ExitCode {
        let result = crate::read_runtime::with_header_jvm(|env| {
            let raw = crate::command_line_program::platformArguments(env, args)?;
            match execute_in_jvm(tool, raw, env) {
                Ok(()) => Ok(ExitCode::SUCCESS),
                Err(e) => {
                    let Failure(status, message) = pending(env, e);
                    crate::command_line_program::printErrorLine(env, &message)?;
                    Ok(ExitCode::from(status))
                }
            }
        });
        match result {
            Ok(code) => code,
            Err(Failure(status, message)) => {
                eprintln!("{message}");
                ExitCode::from(status)
            }
        }
    }

    // Command-line metadata transcribed from the pinned input/tool argument declarations.
    pub(crate) const ARGUMENTS: &[Argument] = &[
        crate::command_line_program::GATK_CONFIG_FILE,
        crate::command_line_program::VERBOSITY,
        crate::command_line_program::NIO_PROJECT_FOR_REQUESTER_PAYS,
        crate::command_line_program::NIO_MAX_REOPENS,
        crate::gatk_tool::cloudIndexPrefetchBuffer,
        crate::gatk_tool::cloudPrefetchBuffer,
        crate::command_line_program::QUIET,
        crate::command_line_program::tmpDir,
        crate::gatk_tool::secondsBetweenProgressUpdates,
        crate::default_gatk_read_filter_argument_collection::userEnabledReadFilterNames,
        crate::default_gatk_read_filter_argument_collection::userEnabledInvertedReadFilterNames,
        crate::default_gatk_read_filter_argument_collection::userDisabledReadFilterNames,
        crate::default_gatk_read_filter_argument_collection::disableToolDefaultReadFilters,
        crate::ambiguous_base_read_filter::maxAmbiguousBaseFraction,
        crate::ambiguous_base_read_filter::maxAmbiguousBases,
        crate::jexl_expression_read_tag_value_filter::filterExpressions,
        crate::mate_distant_read_filter::mateTooDistantLength,
        crate::library_read_filter::libraryToKeep,
        crate::read_strand_filter::keepOnlyReverse,
        crate::read_walker::mapping_quality_filter::minMappingQualityScore,
        crate::read_walker::mapping_quality_filter::maxMappingQualityScore,
        crate::overclipped_read_filter::minAlignedBases,
        crate::overclipped_read_filter::doNotRequireSoftClipsOnBothEnds,
        crate::excessive_end_clipped_read_filter::maxClippedBases,
        crate::interval_overlap_read_filter::intervalStrings,
        crate::platform_unit_read_filter::blackListedLanes,
        crate::read_group_read_filter::readGroup,
        crate::read_group_black_list_read_filter::blackList,
        crate::soft_clipped_read_filter::maximumSoftClippedRatio,
        crate::soft_clipped_read_filter::maximumLeadingTrailingSoftClippedRatio,
        crate::read_walker::fragment_length_filter::maxFragmentLength,
        crate::read_walker::fragment_length_filter::minFragmentLength,
        crate::read_name_read_filter::readNames,
        crate::sample_read_filter::samplesToKeep,
        crate::read_tag_value_filter::readFilterTagName,
        crate::read_tag_value_filter::readFilterTagComp,
        crate::read_tag_value_filter::readFilterTagOp,
        crate::read_walker::read_length_filter::maxReadLength,
        crate::read_walker::read_length_filter::minReadLength,
        crate::platform_read_filter::PLFilterNames,
        crate::flow_based_t_p_attribute_valid_read_filter::maxHmer,

        crate::gatk_tool::disableBamIndexCaching,
        crate::gatk_tool::createOutputBamIndex,
        crate::gatk_tool::createOutputBamMD5,
        crate::gatk_tool::outputCramVersion,
        crate::gatk_tool::createOutputVariantIndex,
        crate::gatk_tool::createOutputVariantMD5,
        crate::gatk_tool::maxVariantsPerShard,
        crate::gatk_tool::lenientVCFProcessing,
        crate::gatk_tool::addOutputSAMProgramRecord,
        crate::gatk_tool::addOutputVCFCommandLine,
        crate::gatk_tool::outputSitesOnlyVCFs,


        crate::gatk_tool::masterSequenceDictionaryFilename,
        crate::interval_argument_collection::excludeIntervalStrings,
        crate::interval_argument_collection::intervalSetRule,
        crate::interval_argument_collection::intervalMergingRule,
        crate::interval_argument_collection::intervalPadding,
        crate::interval_argument_collection::intervalExclusionPadding,

        // cmdline/argumentcollections/RequiredReadInputArgumentCollection.readFilesNames
        Argument {name:"input",short:"I",kind:"GATKPath",cardinality:Cardinality::ManyRequired,doc:"BAM/SAM/CRAM file containing reads"},
        // tools/PrintReadsHeader.outputFile
        Argument {name:"output",short:"O",kind:"GATKPath",cardinality:Cardinality::Required,doc:"file to write the bam header to"},
        // cmdline/argumentcollections/SequenceDictionaryValidationArgumentCollection.disableSequenceDictionaryValidation
        crate::sequence_dictionary_validation_argument_collection::disableSequenceDictionaryValidation,
        // cmdline/argumentcollections/OptionalIntervalArgumentCollection.intervalStrings
        Argument {name:"intervals",short:"L",kind:"String",cardinality:Cardinality::ManyOptional,doc:"One or more genomic intervals over which to operate"},
        // cmdline/argumentcollections/ReadInputArgumentCollection.readIndices
        crate::read_input_argument_collection::readIndices,
        // cmdline/argumentcollections/ReadInputArgumentCollection.readValidationStringency
        crate::read_input_argument_collection::readValidationStringency,
        // cmdline/argumentcollections/OptionalReferenceInputArgumentCollection.referenceInputPathSpecifier
        crate::optional_reference_input_argument_collection::referenceInputPathSpecifier,
        crate::command_line_program::useJdkDeflater,
        crate::command_line_program::useJdkInflater,
    ];
}
