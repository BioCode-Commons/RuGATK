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
    pub(crate) fn createSAMWriter(
        &self,
        env: &mut JNIEnv<'j>,
        opt: &Options,
        tool_name: &str,
        pre_sorted: bool,
    ) -> Result<crate::sam_file_gatk_read_writer::SAMFileGATKReadWriter> {
        let header = self.getHeaderForReads(env)?;
        Self::createSAMWriterAt(
            env,
            &header,
            opt,
            opt.output.as_deref().expect("validated output"),
            tool_name,
            pre_sorted,
        )
    }

    pub(crate) fn createSAMWriterAt(
        env: &mut JNIEnv<'j>,
        input_header: &JObject,
        opt: &Options,
        output_path: &str,
        tool_name: &str,
        pre_sorted: bool,
    ) -> Result<crate::sam_file_gatk_read_writer::SAMFileGATKReadWriter> {
        use crate::reference_input_argument_collection::ReferenceInputArgumentCollection;
        let output = crate::gatk_path::parse(env,"output",output_path,None)?;
        if opt.referenceArguments.getReferenceSpecifier().is_none() && env.call_method(&output, "isCram", "()Z", &[])?.z()? {
            return Err(Failure(2,"A reference file is required when using CRAM files.  A reference is specified with the -R command line argument.".into()));
        }
        let path = crate::reference_types::nio(env, &output)?;
        let reference = match opt.referenceArguments.getReferencePath(env)? {Some(path)=>path,None=>JObject::null()};
        let header = Self::getHeaderForSAMWriter(env, input_header, opt, tool_name)?;
        let version =
            crate::read_utils::getCRAMVersion(env, opt.writers.outputCramVersion.as_deref())?;
        use crate::java_stack_trace::{AtJavaSite, Site};
        crate::read_utils::createCommonSAMWriter(
            env,
            &path,
            &reference,
            &header,
            pre_sorted,
            opt.writers.createOutputBamIndex,
            opt.writers.createOutputBamMD5,
            &version,
        )
        .at_pending(
            env,
            Site::new(
                "org.broadinstitute.hellbender.engine.GATKTool",
                "createSAMWriter",
                "GATKTool.java",
                867,
            ),
        )
    }
    fn getHeaderForSAMWriter(
        env: &mut JNIEnv<'j>,
        input_header: &JObject,
        opt: &Options,
        tool_name: &str,
    ) -> Result<JObject<'j>> {
        let header = env.new_local_ref(input_header)?;
        if opt.writers.addOutputSAMProgramRecord {
            let id = Self::createProgramGroupID(env, &header, tool_name)?;
            let pg = env.new_object(
                "htsjdk/samtools/SAMProgramRecord",
                "(Ljava/lang/String;)V",
                &[(&id).into()],
            )?;
            let version = crate::runtime_utils::getVersion(env)?;
            for (method, value) in [
                ("setProgramVersion", version.as_str()),
                ("setCommandLine", opt.command_line.as_str()),
                ("setProgramName", tool_name),
            ] {
                let value = env.new_string(value)?;
                env.call_method(&pg, method, "(Ljava/lang/String;)V", &[(&value).into()])?;
            }
            env.call_method(
                &header,
                "addProgramRecord",
                "(Lhtsjdk/samtools/SAMProgramRecord;)V",
                &[(&pg).into()],
            )?;
        }
        Ok(header)
    }
    fn createProgramGroupID(
        env: &mut JNIEnv<'j>,
        header: &JObject,
        tool_name: &str,
    ) -> Result<jni::objects::JString<'j>> {
        let mut n = 0;
        let id = loop {
            let id = if n == 0 {
                tool_name.to_owned()
            } else {
                format!("{tool_name}.{n}")
            };
            let id = env.new_string(id)?;
            if env
                .call_method(
                    header,
                    "getProgramRecord",
                    "(Ljava/lang/String;)Lhtsjdk/samtools/SAMProgramRecord;",
                    &[(&id).into()],
                )?
                .l()?
                .is_null()
            {
                break id;
            }
            n += 1;
        };
        Ok(id)
    }

    pub(crate) fn onStartup(env: &mut JNIEnv<'j>, options: &Options) -> Result<Self> {
        Self::onStartupWithReadsAndHeader(env, options, None, None)
    }

    pub(crate) fn onStartupWithReadsAndHeader(
        env: &mut JNIEnv<'j>, options: &Options, header: Option<&mut crate::feature_data_source::HeaderFeature>,
        retained: Option<&mut Option<crate::reference_file_source::ReferenceFileSource>>,
    ) -> Result<Self> {
        Self::onStartupWithReadsAndFeatures(env, options, retained, header.is_some(), |env| {
            Self::initializeHeaderFeature(env, options, header)
        })
    }

    /// Register side inputs after the read source, before resolving intervals.
    /// The caller retains the open feature readers through traversal and shutdown.
    pub(crate) fn onStartupWithReadsAndFeatures<F: IntoIterator<Item = JObject<'j>>>(
        env: &mut JNIEnv<'j>, options: &Options,
        retained: Option<&mut Option<crate::reference_file_source::ReferenceFileSource>>,
        has_features: bool,
        initialize: impl FnOnce(&mut JNIEnv<'j>) -> Result<F>,
    ) -> Result<Self> {
        use crate::java_stack_trace::AtJavaSite;
        let master = Self::loadMasterSequenceDictionary(env, options).at_pending(
            env,
            crate::java_stack_trace::Site::new(
                "org.broadinstitute.hellbender.engine.GATKTool", "onStartup", "GATKTool.java", 736,
            ),
        )?;
        let reference = {
            use crate::java_stack_trace::{CallerScope, Site};
            let _startup = CallerScope::enter(&[Site::new(
                "org.broadinstitute.hellbender.engine.GATKTool",
                "onStartup",
                "GATKTool.java",
                738,
            )]);
            Self::initializeReference(env, &options.referenceArguments, retained)?
        };
        let (mut tool, cram) = {
            use crate::java_stack_trace::{CallerScope,Site};
            let _startup=CallerScope::enter(&[Site::new("org.broadinstitute.hellbender.engine.GATKTool","onStartup","GATKTool.java",740)]);
            Self::initializeReads(env,options,reference.as_ref().map(|(path,_)|path))?
        };
        let validated = (|| -> Result<()> {
            if reference.is_none() && master.is_none() && !has_features && !options.intervals.intervalsSpecified() {
                return Ok(());
            }
            let feature = initialize(env)?;
            let reads_header = tool.getHeaderForReads(env)?;
            let reads = dictionary(env, &reads_header)?;
            let ref_dict = reference.as_ref().map(|(_, d)| d);
            let best = master.as_ref().or(ref_dict).unwrap_or(&reads);
            if options.intervals.intervalsSpecified() {
                use crate::java_stack_trace::{CallerScope, Site};
                let class = "org.broadinstitute.hellbender.engine.GATKTool";
                // getIntervals() returns the intervals from the same cached traversal parameters.
                let _intervals = CallerScope::enter(&[
                    Site::new(class, "onStartup", "GATKTool.java", 744),
                    Site::new(class, "initializeIntervals", "GATKTool.java", 541),
                    crate::interval_argument_collection::site("getIntervals", 111),
                ]);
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
                let dictionaries = feature.into_iter().collect::<Vec<_>>();
                Self::validateSequenceDictionaries(env, master.as_ref(), ref_dict, Some(&reads), cram, &dictionaries)?;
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
        reference_arguments: &impl crate::reference_input_argument_collection::ReferenceInputArgumentCollection,
    ) -> Result<Option<Self>> {
        Self::onStartupWithOptionalReadsAndHeader(env, options, reference_arguments, None)
    }

    /// GenomicsDBImport's optional --header is a FeatureInput. Its dictionary
    /// is also the tool's best dictionary, even in the presence of -R or -I.
    pub(crate) fn onStartupWithOptionalReadsAndHeader(
        env: &mut JNIEnv<'j>,
        options: &Options,
        reference_arguments: &impl crate::reference_input_argument_collection::ReferenceInputArgumentCollection,
        header: Option<&mut crate::feature_data_source::HeaderFeature>,
    ) -> Result<Option<Self>> {
        if !options.inputs.is_empty() {
            return Self::onStartupWithReadsAndHeader(env, options, header, None).map(Some);
        }
        use crate::java_stack_trace::AtJavaSite;
        let master = Self::loadMasterSequenceDictionary(env, options).at_pending(
            env,
            crate::java_stack_trace::Site::new(
                "org.broadinstitute.hellbender.engine.GATKTool", "onStartup", "GATKTool.java", 736,
            ),
        )?;
        let source = Self::initializeReference(env, reference_arguments, None)?;
        let reference = source.as_ref().map(|(_,dict)|dict);
        let feature = Self::initializeHeaderFeature(env, options, header)?;
        if options.intervals.intervalsSpecified() {
            let best = master.as_ref().or(reference).ok_or_else(|| Failure(2,"We require a sequence dictionary from a reference, a source of reads, or a source of variants to process intervals.  Since reference and reads files generally contain sequence dictionaries, this error most commonly occurs for VariantWalkers that do not require a reference or reads.  You can fix the problem by passing a reference file with a sequence dictionary via the -R argument or you can run the tool UpdateVCFSequenceDictionary on your vcf.".into()))?;
            options.intervals.getIntervals(env, best)?;
        }
        if options.sequence_dictionary_validation_arguments.performSequenceDictionaryValidation() {
            Self::validateSequenceDictionaries(env, master.as_ref(), reference, None, false, feature.as_slice())?;
        }
        Ok(None)
    }
    fn initializeHeaderFeature(
        env: &mut JNIEnv<'j>, options: &Options,
        header: Option<&mut crate::feature_data_source::HeaderFeature>,
    ) -> Result<Option<JObject<'j>>> {
        let Some(header) = header else { return Ok(None) };
        header.open(
            env, options.cloud_data.unwrap_or(0), options.cloud_index.unwrap_or(0),
            options.sequence_dictionary_validation_arguments.performSequenceDictionaryValidation(),
        )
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
        retained: Option<&mut Option<crate::reference_file_source::ReferenceFileSource>>,
    ) -> crate::reference_types::HtsResult<Option<(JObject<'j>, JObject<'j>)>> {
        use crate::java_stack_trace::{CallerScope, Site};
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
        if let Some(slot) = retained {
            use crate::reference_data_source::ReferenceDataSource;
            let source = slot.insert(crate::reference_file_source::ReferenceFileSource::for_traversal(env, &path)?);
            return Ok(Some((path, source.getSequenceDictionary(env)?)));
        }
        let reader = cached_reference::CachingIndexedFastaSequenceFile::new(env, &path)?;
        let dictionary = reader.getSequenceDictionary(env)?;
        reader.close(env)?;
        Ok(Some((path, dictionary)))
    }

    pub(crate) fn loadMasterSequenceDictionary(
        env: &mut JNIEnv<'j>,
        options: &Options,
    ) -> Result<Option<JObject<'j>>> {
        options
            .master
            .as_deref()
            .map(|p| Self::masterDictionaryFromPath(env, p))
            .transpose()
    }
    fn masterDictionaryFromPath(env: &mut JNIEnv<'j>, path: &str) -> Result<JObject<'j>> {
        use crate::java_stack_trace::{AtJavaSite, Site};
        reference_utils::loadFastaDictionary(env, path)
            .at_pending(env, Site::new(
                "org.broadinstitute.hellbender.engine.GATKTool",
                "loadMasterSequenceDictionary", "GATKTool.java", 642,
            ))
    }
    pub(crate) fn variantMasterDictionary(env: &mut JNIEnv<'j>, path: &str) -> Result<JObject<'j>> {
        use crate::java_stack_trace::{diagnostic, Site};
        Self::masterDictionaryFromPath(env, path).map_err(|error| {
            if !env.exception_check().unwrap_or(false) {
                return error;
            }
            let mut sites = vec![Site::new(
                "org.broadinstitute.hellbender.engine.GATKTool", "onStartup", "GATKTool.java", 736,
            )];
            sites.extend(variantWalkerCallers(true));
            diagnostic(env, error, &sites)
        })
    }
    pub(crate) fn initializeReads(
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
            let mut error = Failure(
                2,
                "A reference file is required when using CRAM files.  A reference is specified with the -R command line argument.".into(),
            );
            let callers = CallerScope::frames();
            let tool = "org.broadinstitute.hellbender.engine.GATKTool";
            if callers.first().is_some_and(|site| site.class == tool && site.method == "onStartup") {
                let mut sites = vec![
                    Site::new("org.broadinstitute.hellbender.exceptions.UserException", "<clinit>", "UserException.java", 109),
                    Site::new(tool, "makeSamReaderFactory", "GATKTool.java", 482),
                    Site::new(tool, "initializeReads", "GATKTool.java", 466),
                ];
                sites.extend(callers);
                error = error.with_java_trace("org.broadinstitute.hellbender.exceptions.UserException$MissingReference", &sites);
            }
            return Err(error);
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
    pub(crate) fn validateInputDictionaries(
        env: &mut JNIEnv,
        master: Option<&JObject>,
        reference: Option<&JObject>,
        reads: Option<&JObject>,
        cram: bool,
    ) -> Result<()> {
        Self::validateSequenceDictionaries(env, master, reference, reads, cram, &[])
    }

    fn validateSequenceDictionaries(
        env: &mut JNIEnv,
        master: Option<&JObject>,
        reference: Option<&JObject>,
        reads: Option<&JObject>,
        cram: bool,
        headers: &[JObject],
    ) -> Result<()> {
        let mut compare = |first, left: &JObject, second, right: &JObject, superset, line| {
            if headers.is_empty() {
                return validateDictionaryObjects(env, first, left, second, right, superset);
            }
            validateHeaderDictionaryPair(
                (first, &crate::reference_types::get_sequences(env, left)?),
                (second, &crate::reference_types::get_sequences(env, right)?),
                superset, line,
            )
        };
        if let Some(master) = master {
            if let Some(reads) = reads {
                compare("master sequence dictionary", master, "reads", reads, cram, 792)?;
            }
            if let Some(reference) = reference {
                compare("master sequence dictionary", master, "reference", reference, cram, 798)?;
            }
            for feature in headers {
                compare("master sequence dictionary", master, "features", feature, false, 804)?;
            }
        }
        if let (Some(reference), Some(reads)) = (reference, reads) {
            compare("reference", reference, "reads", reads, cram, if cram { 812 } else { 816 })?;
        }
        let best = master.or(reference).or(reads).or(match headers {
            [single] => Some(single),
            _ => None,
        });
        for feature in headers {
            if let Some(reference) = reference {
                compare("reference", reference, "features", feature, false, 825)?;
            }
            if let Some(reads) = reads {
                compare("reads", reads, "features", feature, false, 828)?;
            }
            if let Some(best) = best {
                compare("best available", best, "features", feature, false, 831)?;
            }
        }
        Ok(())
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

#[allow(non_snake_case)]
fn validateHeaderDictionaryPair(
    (name, first): (&str, &[(String, i32)]),
    (other, second): (&str, &[(String, i32)]),
    superset: bool,
    caller: i32,
) -> Result<()> {
    use crate::java_stack_trace::{CallerScope, Site};
    use crate::sequence_dictionary_utils::{compareDictionaries, SequenceDictionaryCompatibility};
    sequence_dictionary_utils::validateDictionaries(name, first, other, second, superset)
        .map_err(|error| {
            let line = match compareDictionaries(first, second, false) {
                SequenceDictionaryCompatibility::NO_COMMON_CONTIGS => 170,
                SequenceDictionaryCompatibility::UNEQUAL_COMMON_CONTIGS => 177,
                SequenceDictionaryCompatibility::COMMON_SUBSET if superset => 166,
                _ => return error,
            };
            let validate = |line| Site::new("org.broadinstitute.hellbender.utils.SequenceDictionaryUtils",
                "validateDictionaries", "SequenceDictionaryUtils.java", line);
            let tool = "org.broadinstitute.hellbender.engine.GATKTool";
            let mut frames = vec![validate(line)];
            match caller {
                792 | 798 => {} // direct invocation of the six-argument overload
                812 => frames.push(Site::new(
                    "org.broadinstitute.hellbender.utils.SequenceDictionaryUtils",
                    "validateCRAMDictionaryAgainstReference", "SequenceDictionaryUtils.java", 124,
                )),
                _ => frames.push(validate(98)),
            }
            frames.extend([
                Site::new(tool, "validateSequenceDictionaries", "GATKTool.java", caller),
                Site::new(tool, "onStartup", "GATKTool.java", 747),
            ]);
            frames.extend(CallerScope::frames());
            error.with_java_trace(
                "org.broadinstitute.hellbender.exceptions.UserException$IncompatibleSequenceDictionaries",
                &frames,
            )
        })
}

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

/// ReadWalker subclasses that write through the release SAMFileWriter.
#[allow(non_snake_case)]
pub(crate) trait SAMWriterReadWalker {
    const OWNER: &'static str;
    fn onTraversalStart<'j>(
        env: &mut JNIEnv<'j>,
        engine: &GATKTool<'j>,
        opt: &Options,
    ) -> Result<crate::sam_file_gatk_read_writer::SAMFileGATKReadWriter>;
    fn apply(
        read: &mut crate::sam_record_read::ReadData,
        output: &crate::sam_file_gatk_read_writer::SAMFileGATKReadWriter,
    ) -> Result<()>;
    fn closeTool(
        env: &mut JNIEnv,
        output: &crate::sam_file_gatk_read_writer::SAMFileGATKReadWriter,
    ) -> Result<()>;
}
#[allow(non_snake_case)]
fn doWork<'j, T: SAMWriterReadWalker>(
    env: &mut JNIEnv<'j>,
    engine: &GATKTool<'j>,
    opt: &Options,
    meter: &mut crate::progress_meter::ProgressMeter,
) -> Result<()> {
    use crate::java_stack_trace::{AtJavaSite, CallerScope, Site};
    use crate::reference_types::pending;
    let output = T::onTraversalStart(env, engine, opt)
        .at_pending(
            env,
            Site::new(
                "org.broadinstitute.hellbender.engine.GATKTool",
                "doWork",
                "GATKTool.java",
                1124,
            ),
        )
        .map_err(|error| {
            if env.exception_check().unwrap_or(false) {
                crate::java_stack_trace::diagnostic(env, error, &CallerScope::frames())
            } else {
                error
            }
        })?;

    let (result, primary) = crate::java_stack_trace::capture_diagnostic(|| {
        (|| -> Result<()> {
            meter.start(env)?;
            let _work = CallerScope::enter(&[Site::new(
                "org.broadinstitute.hellbender.engine.GATKTool", "doWork", "GATKTool.java", 1126,
            )]);
            crate::read_walker::traverse(env, engine, opt, &output.header, T::OWNER, meter, |read| {
                T::apply(read, &output)
            })?;
            meter.stop(env)
        })().map_err(|e| pending(env, e))
    });
    let (closed, secondary) = crate::java_stack_trace::capture_diagnostic(|| {
        let line = if result.is_err() { 1123 } else { 1131 };
        let _close = CallerScope::enter(&[Site::new(
            "org.broadinstitute.hellbender.engine.GATKTool", "doWork", "GATKTool.java", line,
        )]);
        T::closeTool(env, &output).map_err(|error| {
            if env.exception_check().unwrap_or(false) {
                crate::java_stack_trace::diagnostic(env, error, &CallerScope::frames())
            } else {
                error
            }
        })
    });
    crate::java_stack_trace::finish_writer_resource(env, result, primary, closed, secondary)
}
// Release argument declaration order and annotation defaults, as visited by Barclay.
pub(crate) const DECLARATIONS: &[(&str, &str)] = &[
    ("output", "null"),
    ("intervals", "null"),
    ("exclude-intervals", "null"),
    ("interval-set-rule", "UNION"),
    ("interval-padding", "0"),
    ("interval-exclusion-padding", "0"),
    ("interval-merging-rule", "ALL"),
    ("input", "null"),
    ("read-validation-stringency", "SILENT"),
    ("read-index", "null"),
    ("reference", "null"),
    ("sequence-dictionary", "null"),
    ("seconds-between-progress-updates", "10.0"),
    ("disable-sequence-dictionary-validation", "false"),
    ("create-output-bam-index", "true"),
    ("create-output-bam-md5", "false"),
    ("output-cram-version", "3.1"),
    ("create-output-variant-index", "true"),
    ("create-output-variant-md5", "false"),
    ("max-variants-per-shard", "0"),
    ("lenient", "false"),
    ("add-output-sam-program-record", "true"),
    ("add-output-vcf-command-line", "true"),
    ("cloud-prefetch-buffer", "40"),
    ("cloud-index-prefetch-buffer", "-1"),
    ("disable-bam-index-caching", "false"),
    ("sites-only-vcf-output", "false"),
    ("tmp-dir", "null"),
    ("help", "false"),
    ("version", "false"),
    ("arguments_file", "null"),
    ("showHidden", "false"),
    ("verbosity", "INFO"),
    ("QUIET", "false"),
    ("use-jdk-deflater", "false"),
    ("use-jdk-inflater", "false"),
    ("gcs-max-retries", "20"),
    ("gcs-project-for-requester-pays", ""),
    ("gatk-config-file", "null"),
    ("read-filter", "null"),
    ("inverted-read-filter", "null"),
    ("disable-read-filter", "null"),
    ("disable-tool-default-read-filters", "false"),
    ("ambig-filter-frac", "0.05"),
    ("ambig-filter-bases", "null"),
    ("read-filter-expression", "null"),
    ("mate-too-distant-length", "1000"),
    ("library", "null"),
    ("keep-reverse-strand-only", "null"),
    ("minimum-mapping-quality", "10"),
    ("maximum-mapping-quality", "null"),
    ("filter-too-short", "30"),
    ("dont-require-soft-clips-both-ends", "false"),
    ("max-clipped-bases", "1000"),
    ("keep-intervals", "null"),
    ("black-listed-lanes", "null"),
    ("keep-read-group", "null"),
    ("read-group-black-list", "null"),
    ("max-soft-clipped-ratio", "null"),
    ("max-soft-clipped-leading-trailing-ratio", "null"),
    ("max-fragment-length", "1000000"),
    ("min-fragment-length", "0"),
    ("read-name", "null"),
    ("sample", "null"),
    ("read-filter-tag", "null"),
    ("read-filter-tag-comp", "0.0"),
    ("read-filter-tag-op", "EQUAL"),
    ("max-read-length", "null"),
    ("min-read-length", "1"),
    ("platform-filter-name", "null"),
    ("read-filter-max-hmer", "12"),
];

/// Shared read-tool startup and GATK argument declarations.
pub(crate) mod cli {
    use crate::command_line_program::{Argument, Cardinality};
    use crate::gatk_tool::GATKTool;
    #[derive(Clone, Copy, PartialEq, Eq)]
    pub(crate) enum ReadTool {
        Header,
        SampleName,
        CountReads,
        CountBases,
        FlagStat,
        Reads,
        AddOriginalAlignmentTags,
        UnmarkDuplicates,
        RevertBaseQualityScores,
        FixMisencodedBaseQualityReads,
        SplitReads,
    }
    impl ReadTool {
        pub(crate) fn name(self) -> &'static str {
            match self {
                Self::Header => "PrintReadsHeader",
                Self::SampleName => "GetSampleName",
                Self::CountReads => "CountReads",
                Self::CountBases => "CountBases",
                Self::FlagStat => "FlagStat",
                Self::Reads => "PrintReads",
                Self::UnmarkDuplicates => "UnmarkDuplicates",
                Self::AddOriginalAlignmentTags => "AddOriginalAlignmentTags",
                Self::RevertBaseQualityScores => "RevertBaseQualityScores",
                Self::FixMisencodedBaseQualityReads => "FixMisencodedBaseQualityReads",
                Self::SplitReads => "SplitReads",
            }
        }
        fn walks_reads(self) -> bool {
            !matches!(self, Self::Header | Self::SampleName)
        }
        fn counts(self) -> bool {
            matches!(self, Self::CountReads | Self::CountBases | Self::FlagStat)
        }
        fn default_filter(self) -> &'static str {
            match self {
                Self::UnmarkDuplicates => crate::unmark_duplicates::getDefaultReadFilters(),
                Self::RevertBaseQualityScores => crate::revert_base_quality_scores::getDefaultReadFilters(),
                _ => "WellformedReadFilter",
            }
        }
        fn summary(self) -> &'static str {
            match self {
                Self::Header => {
                    "Prints the header from the input SAM/BAM/CRAM file to a textual output file"
                }
                Self::SampleName => crate::get_sample_name::SUMMARY,
                Self::CountReads => crate::count_reads::SUMMARY,
                Self::CountBases => crate::count_bases::SUMMARY,
                Self::FlagStat => crate::flag_stat::SUMMARY,
                Self::Reads => "Prints reads from the input SAM/BAM/CRAM file to the SAM/BAM/CRAM file.",
                Self::SplitReads => crate::split_reads::SUMMARY,
                Self::UnmarkDuplicates => crate::unmark_duplicates::USAGE_DETAILS,
                Self::AddOriginalAlignmentTags => crate::add_original_alignment_tags::SUMMARY,
                Self::RevertBaseQualityScores => crate::revert_base_quality_scores::USAGE_DETAILS,
                Self::FixMisencodedBaseQualityReads => crate::fix_misencoded_base_quality_reads::SUMMARY,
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
        pub(crate) command_line: String,
        pub(crate) split: crate::split_reads::SplitOptions,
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
        pub(crate) url_encode: bool,
        pub(crate) seconds_between_updates: Option<f64>,
        pub(crate) writers: crate::gatk_tool::WriterArguments,
        pub(crate) read_filters:
            crate::read_walker::filter_options::header::GATKReadFilterPluginDescriptor,
        pub(crate) use_jdk_inflater: Option<bool>,
        pub(crate) use_jdk_deflater: Option<bool>,
        pub(crate) disable_bam_index_caching: Option<bool>,
        pub(crate) sequence_dictionary_validation_arguments: crate::sequence_dictionary_validation_argument_collection::StandardValidationCollection,
        pub(crate) output: Option<String>,
        pub(crate) intervals: crate::optional_interval_argument_collection::OptionalIntervalArgumentCollection,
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
            Self::parseWithDefaults(env, fields, config, read_tool, values, path_tags, enabled, &[])
        }
        #[allow(clippy::too_many_arguments)]
        pub(crate) fn parseWithDefaults(
            env: &mut JNIEnv,
            fields: &[Argument],
            config: &crate::gatk_config::GATKConfig,
            read_tool: Option<ReadTool>,
            values: Vec<(&Argument, Vec<String>)>,
            path_tags: std::collections::BTreeMap<&'static str,Vec<Option<String>>>,
            enabled: &mut Option<Vec<String>>,
            defaults: &'static [&'static str],
        ) -> Result<Self> {
            let mut opt = Self {
                verbosity: Some("INFO".to_owned()),
                cloud_data: Some(config.cloudPrefetchBuffer()),
                cloud_index: Some(config.cloudIndexPrefetchBuffer()),
                retries: Some(config.gcsMaxRetries()),
                payer: Some(config.gcsProjectForRequesterPays().to_owned()),
                readArguments: crate::required_read_input_argument_collection::RequiredReadInputArgumentCollection::new(env)?,
                command_line: String::new(), split: Default::default(),
                referenceArguments: Default::default(), inputs: Vec::new(),
                tmp_dir: None, quiet: false, url_encode: false, seconds_between_updates: None, writers: Default::default(), read_filters: Default::default(),
                use_jdk_inflater: None,use_jdk_deflater: None,disable_bam_index_caching: None,
                sequence_dictionary_validation_arguments: Default::default(),output:None,intervals:Default::default(),master:None
            };
            opt.intervals.use_walker_logger = true;
            opt.read_filters.tool_defaults = defaults;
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
                    "use-url-encoding" => opt.url_encode = boolean,
                    "tmp-dir" => opt.tmp_dir = val.map(str::to_owned),
                    "output" => opt.output = val.map(str::to_owned),
                    "sequence-dictionary" => opt.master = val.map(str::to_owned),
                    "intervals" => {
                        for value in values { opt.intervals.addToIntervalStrings(Some(value))?; }
                    }
                    "exclude-intervals" => opt.intervals.excludeIntervalStrings = values,
                    "disable-bam-index-caching" => opt.disable_bam_index_caching = Some(boolean),
                    "split-sample" => opt.split.sample = boolean,
                    "split-read-group" => opt.split.read_group = boolean,
                    "split-library-name" => opt.split.library = boolean,
                    "disable-sequence-dictionary-validation" => {
                        opt.sequence_dictionary_validation_arguments
                            .disableSequenceDictionaryValidation = boolean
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
            if !read_tool.is_some_and(ReadTool::counts) && fields.iter().any(|a| a.name == "output" && matches!(a.cardinality, Cardinality::Required)) && opt.output.is_none() {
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
        crate::command_line_program::getUsageWithReadFilter(
            env,
            tool.name(),
            tool.summary(),
            tool.default_filter(),
            config,
            fields,
            enabled,
        )
        .map(|text| if tool == ReadTool::AddOriginalAlignmentTags {
            format!("\n\n**EXPERIMENTAL FEATURE - USE AT YOUR OWN RISK**\n\n{text}")
        } else { text })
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
            crate::main_program::print_version_to_system_out(env)?;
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
        if tool == ReadTool::SplitReads {
            fields.extend_from_slice(crate::split_reads::ARGUMENTS);
        }
        if tool == ReadTool::SampleName {
            fields.push(crate::get_sample_name::URL_ENCODING);
            if let Some(f) = fields.iter_mut().find(|f| f.name == "output") {
                f.doc = crate::get_sample_name::OUTPUT_DOC;
            }
        } else if tool.walks_reads() {
            if let Some(f) = fields.iter_mut().find(|f| f.name == "output") {
                if tool.counts() {
                    f.doc = "Optional output file";
                    f.cardinality = Cardinality::Optional;
                } else if tool == ReadTool::SplitReads {
                    f.doc = "The directory to output SAM/BAM/CRAM files.";
                } else {
                    f.doc = "Write output to this file";
                }
            }
        }
        let writes_reads = matches!(tool, ReadTool::Reads | ReadTool::SplitReads | ReadTool::UnmarkDuplicates | ReadTool::AddOriginalAlignmentTags
            | ReadTool::RevertBaseQualityScores | ReadTool::FixMisencodedBaseQualityReads);
        let mut display = crate::command_line_program::ArgumentDisplay::default();
        let parsed = crate::command_line_program::parseWithDisplay(
            env, &fields, args, writes_reads.then_some(&mut display),
        );
        use crate::command_line_program::ParsedArguments;
        let mut enabled = None;
        let options = match parsed {
            Ok(ParsedArguments::Help) => {
                eprint!("{}", usage(env, tool, &config, None, &fields)?);
                println!("Tool returned:\n0");
                return Ok(());
            }
            Ok(ParsedArguments::Version) => {
                eprintln!("Version:{}", crate::runtime_utils::getVersion(env)?);
                println!("Tool returned:\n0");
                return Ok(());
            }
            Ok(ParsedArguments::Values(v,tags)) => {
                // The command line is needed only by getHeaderForSAMWriter's program record.
                let omit_program = v.iter().any(|(arg, values)| {
                    arg.name == "add-output-sam-program-record"
                        && values.first().is_some_and(|value| value.eq_ignore_ascii_case("false"))
                });
                let cmd = if writes_reads && !omit_program {
                    let split_declarations;
                    let declarations = if tool == ReadTool::SplitReads {
                        split_declarations =
                            crate::split_reads::commandLineDeclarations(super::DECLARATIONS);
                        &split_declarations[..]
                    } else {
                        super::DECLARATIONS
                    };
                    crate::command_line_program::getCommandLine(
                        env,
                        tool.name(),
                        declarations,
                        &fields,
                        &config,
                        &v,
                        &display,
                    )?
                } else {
                    String::new()
                };
                Options::parse(env, &fields, &config, Some(tool), v, tags, &mut enabled).map(|mut o| {
                    o.command_line = cmd;
                    o
                })
            }
            Err(e) => Err(e),
        };
        let options = match options {
            Ok(o) => o,
            Err(crate::reference_types::DetailedFailure(1, message, _)) => {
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
            let owner = match tool {
                ReadTool::UnmarkDuplicates => crate::unmark_duplicates::OWNER.to_owned(),
                ReadTool::RevertBaseQualityScores => crate::revert_base_quality_scores::OWNER.to_owned(),
                _ => format!("org.broadinstitute.hellbender.tools.{}", tool.name()),
            };
            crate::command_line_program::instanceMainPostParseArgs(
                env,
                &owner,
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
            if tool == ReadTool::AddOriginalAlignmentTags {
                crate::command_line_program::warnOnToolStatus(
                    env, &owner, tool.name(), crate::command_line_program::ToolStatus::Experimental,
                )?;
            }
            let mut engine = None;
            let mut tool_result = None;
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
                    let _walker = (tool.walks_reads()).then(|| {
                        CallerScope::enter(&[Site::new(
                            "org.broadinstitute.hellbender.engine.ReadWalker",
                            "onStartup",
                            "ReadWalker.java",
                            51,
                        )])
                    });
                    engine = Some(GATKTool::onStartup(env, &options).map_err(|error| {
                        if env.exception_check().unwrap_or(false) {
                            crate::java_stack_trace::diagnostic(env, error, &CallerScope::frames())
                        } else {
                            error
                        }
                    })?);
                    let _start = CallerScope::enter(&[Site::new(
                        "org.broadinstitute.hellbender.engine.GATKTool",
                        "onStartup",
                        "GATKTool.java",
                        756,
                    )]);
                    let label = if tool.walks_reads() {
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
                if tool.walks_reads() {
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
                    ReadTool::FlagStat => {
                        let mut stats = crate::flag_stat::FlagStat::default();
                        let header = active.getHeaderForReads(env)?;
                        meter.start(env)?;
                        {
                            let _work = crate::java_stack_trace::CallerScope::enter(&[
                                crate::java_stack_trace::Site::new(
                                    "org.broadinstitute.hellbender.engine.GATKTool",
                                    "doWork", "GATKTool.java", 1126,
                                ),
                            ]);
                            crate::read_walker::traverse(
                                env, active, &options, &header, &owner, &mut meter,
                                |read| stats.apply(read),
                            )?;
                        }
                        meter.stop(env)?;
                        tool_result = Some(stats.onTraversalSuccess(env, options.output.as_deref())?);
                        return Ok(());
                    }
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
                        tool_result = Some(count.to_string());
                        return Ok(());
                    }
                    ReadTool::SampleName => {
                        crate::get_sample_name::on_traversal_start(
                            env,
                            active,
                            options.output.as_deref().expect("validated output"),
                            options.url_encode,
                        )?;
                        meter.start(env)?;
                        return meter.stop(env);
                    }
                    ReadTool::SplitReads => {
                        return crate::split_reads::doWork(env, active, &options, &mut meter)
                    }
                    ReadTool::FixMisencodedBaseQualityReads => {
                        return super::doWork::<crate::fix_misencoded_base_quality_reads::FixMisencodedBaseQualityReads>(
                            env, active, &options, &mut meter,
                        )
                    }
                    ReadTool::RevertBaseQualityScores => {
                        return super::doWork::<crate::revert_base_quality_scores::RevertBaseQualityScores>(
                            env, active, &options, &mut meter,
                        )
                    }
                    ReadTool::AddOriginalAlignmentTags => {
                        return super::doWork::<crate::add_original_alignment_tags::AddOriginalAlignmentTags>(
                            env, active, &options, &mut meter,
                        )
                    }
                    ReadTool::UnmarkDuplicates => {
                        return super::doWork::<crate::unmark_duplicates::UnmarkDuplicates>(
                            env, active, &options, &mut meter,
                        )
                    }
                    ReadTool::Reads => {
                        return super::doWork::<crate::print_reads::PrintReads>(env, active, &options, &mut meter)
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
            if let Some(result) = tool_result {
                crate::command_line_program::system_line(env, "out", &format!("Tool returned:\n{result}"))?;
            }
            Ok(())
        })();
        if let Err(crate::reference_types::DetailedFailure(1, _, _)) = &result {
            eprintln!("{}", usage(env, tool, &config, enabled.as_deref(), &fields)?);
        }
        result.map_err(|e| {
            let crate::reference_types::DetailedFailure(status, message, trace) = pending(env, e);
            if status == 1 || status == 2 {
                Failure(status, crate::command_line_program::diagnosticMessage(env, status, message, trace))
            } else {
                let message = if tool.walks_reads() {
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
                    let crate::reference_types::DetailedFailure(status, message, _) = pending(env, e);
                    crate::command_line_program::printErrorLine(env, &message)?;
                    Ok(ExitCode::from(status))
                }
            }
        });
        match result {
            Ok(code) => code,
            Err(crate::reference_types::DetailedFailure(status, message, _)) => {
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
        crate::optional_interval_argument_collection::intervalStrings,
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


// Original GATK callers around a variant walker's startup or traversal error.
pub(crate) fn variantWalkerCallers(startup: bool) -> Vec<crate::java_stack_trace::Site> {
    use crate::java_stack_trace::Site;
    let caller = if startup {
        Site::new("org.broadinstitute.hellbender.engine.VariantWalker", "onStartup", "VariantWalker.java", 45)
    } else {
        Site::new("org.broadinstitute.hellbender.engine.GATKTool", "doWork", "GATKTool.java", 1124)
    };
    toolCallers(startup, caller)
}

fn toolCallers(startup: bool, caller: crate::java_stack_trace::Site) -> Vec<crate::java_stack_trace::Site> {
    use crate::java_stack_trace::Site;
    const PROGRAM: &str = "org.broadinstitute.hellbender.cmdline.CommandLineProgram";
    const MAIN: &str = "org.broadinstitute.hellbender.Main";
    let mut sites = vec![caller];
    sites.extend([
        Site::new(PROGRAM, "runTool", "CommandLineProgram.java", if startup {148} else {150}),
        Site::new(PROGRAM, "instanceMainPostParseArgs", "CommandLineProgram.java", 203),
        Site::new(PROGRAM, "instanceMain", "CommandLineProgram.java", 222),
        Site::new(MAIN, "runCommandLineProgram", "Main.java", 166),
        Site::new(MAIN, "mainEntry", "Main.java", 209),
        Site::new(MAIN, "main", "Main.java", 306),
    ]);
    sites
}

pub(crate) fn missingOutputFilteringIntervals() -> crate::reference_types::Failure {
    use crate::java_stack_trace::Site;
    missingOutputFilteringIntervalsFor(Site::new(
        "org.broadinstitute.hellbender.engine.VariantWalker", "onStartup", "VariantWalker.java", 45,
    ))
}

pub(crate) fn missingOutputFilteringIntervalsFor(caller: crate::java_stack_trace::Site) -> crate::reference_types::Failure {
    use crate::java_stack_trace::Site;
    let mut sites = vec![Site::new("org.broadinstitute.hellbender.engine.GATKTool", "onStartup", "GATKTool.java", 753)];
    sites.extend(toolCallers(true, caller));
    crate::reference_types::Failure(1, "Argument -L or -XL was missing: Intervals are required if --variant-output-filtering was specified or if the tool uses interval filtering.".into())
        .with_java_trace("org.broadinstitute.barclay.argparser.CommandLineException$MissingArgument", &sites)
}

pub(crate) fn nullVCFWriterPath(site: crate::java_stack_trace::Site) -> crate::reference_types::Failure {
    use crate::java_stack_trace::Site;
    const UTILS: &str = "org.broadinstitute.hellbender.utils.Utils";
    const GATK: &str = "org.broadinstitute.hellbender.engine.GATKTool";
    let mut error = crate::utils::nonNull(&JObject::null()).unwrap_err();
    for frame in [
        Site::new(UTILS, "nonNull", "Utils.java", 643),
        Site::new(UTILS, "nonNull", "Utils.java", 631),
        Site::new(GATK, "createVCFWriter", "GATKTool.java", 914),
        Site::new(GATK, "createVCFWriter", "GATKTool.java", 902),
        site,
    ].into_iter().chain(variantWalkerCallers(false)) {
        error = frame.native(error);
    }
    error
}

pub(crate) fn createVCFWriter(
    env: &mut JNIEnv,
    owner: &str,
    outPath: &JObject,
    sequenceDictionary: &JObject,
    settings: &WriterArguments,
    intervals: &crate::interval_argument_collection::IntervalArgumentCollection<
        impl crate::interval_argument_collection::IntervalString,
    >,
    mode: crate::interval_filtering_vcf_writer::Mode,
) -> Result<Box<dyn crate::sharding_vcf_writer::VariantContextWriter>> {
    use crate::java_stack_trace::{AtJavaSite, Site};
    let site = |line| Site::new(
        "org.broadinstitute.hellbender.engine.GATKTool", "createVCFWriter", "GATKTool.java", line,
    );
    crate::utils::nonNull(outPath)?;
    let mut options = Vec::new();
    if settings.lenientVCFProcessing {
        options.push("ALLOW_MISSING_FIELDS_IN_HEADER");
    }
    if settings.createOutputVariantIndex {
        if sequenceDictionary.is_null() {
            crate::logging_utils::log(env, owner, "warn", "A variant index will not be created - a sequence dictionary is required to create an output index")?;
        } else {
            options.push("INDEX_ON_THE_FLY");
        }
    }
    if settings.outputSitesOnlyVCFs {
        options.push("DO_NOT_WRITE_GENOTYPES");
    }
    let unfilteredWriter: Box<dyn crate::sharding_vcf_writer::VariantContextWriter> =
        if settings.maxVariantsPerShard > 0 {
            let sharded = crate::sharding_vcf_writer::ShardingVCFWriter::new(
                env,
                outPath,
                settings.maxVariantsPerShard,
                sequenceDictionary,
                settings.createOutputVariantMD5,
                options,
            ).at_pending(env, site(942)).at_pending(env, site(902))?;
            Box::new(sharded)
        } else {
            let writer = crate::gatk_variant_context_utils::createVCFWriter(
                env,
                outPath,
                sequenceDictionary,
                settings.createOutputVariantMD5,
                &options,
            ).at_pending(env, site(944)).at_pending(env, site(902))?;
            Box::new(env.new_global_ref(writer)?)
        };
    if mode == crate::interval_filtering_vcf_writer::Mode::Anywhere {
        Ok(unfilteredWriter)
    } else {
        let locs = intervals.getIntervals(env, sequenceDictionary).map_err(|error| {
            error.at_runtime(&[site(954), site(902)])
        })?;
        Ok(Box::new(
            crate::interval_filtering_vcf_writer::IntervalFilteringVcfWriter::new(
                env,
                unfilteredWriter,
                sequenceDictionary,
                locs,
                mode,
            )?,
        ))
    }
}

pub(crate) fn getDefaultToolVCFHeaderLines<'j>(
    env: &mut JNIEnv<'j>,
    includeCommandLine: bool,
    tool: &str,
    command: &str,
) -> Result<JObject<'j>> {
    if !includeCommandLine {
        return Ok(env.new_object("java/util/HashSet", "()V", &[])?);
    }
    let date = env
        .call_static_method(
            "java/time/ZonedDateTime",
            "now",
            "()Ljava/time/ZonedDateTime;",
            &[],
        )?
        .l()?;
    let date = crate::utils::getDateTimeForDisplay(env, &date)?;
    let version = crate::runtime_utils::getVersion(env)?;
    crate::gatk_variant_context_utils::getDefaultVCFHeaderLines(
        env, "GATK", tool, &version, &date, command,
    )
}

/// Share the resolved annotation instances with the caller.
pub(crate) fn makeVariantAnnotations(
    useVariantAnnotations: bool,
    plugin: &crate::gatk_annotation_plugin_descriptor::GATKAnnotationPluginDescriptor,
) -> Result<impl Iterator<Item = &'static str> + '_> {
    if !useVariantAnnotations {
        return Err(Failure(3, "org.broadinstitute.hellbender.exceptions.GATKException: Tool requested variant annotations but has not overridden 'useVariantAnnotations()' to return true".to_owned()));
    }
    Ok(plugin.getResolvedInstances())
}
