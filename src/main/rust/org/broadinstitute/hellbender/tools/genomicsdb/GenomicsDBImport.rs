//! GenomicsDBImport startup, partitioning, traversal and interval export.
//! Genomic positions are 1-based and inclusive. TileDB columns are already
//! global offsets; no conversion belongs on the workspace partition path.
#![allow(non_snake_case)]

// Keep one set of rules for the parsed arguments and the transitional
// adapters. Error translation belongs to the caller.
pub(crate) mod validation {
    pub(crate) fn assertVariantPathsOrSampleNameFileWasSpecified(
        variantPaths: &[String], hasMap: bool, getIntervalsFromExistingWorkspace: bool,
    ) -> Result<(), &'static str> {
        if variantPaths.is_empty() && !hasMap && !getIntervalsFromExistingWorkspace {
            return Err("One of --variant or --sample-name-map must be specified");
        }
        Ok(())
    }

    pub(crate) fn assertOverwriteWorkspaceAndIncrementalImportMutuallyExclusive(
        overwriteExistingWorkspace: bool, doIncrementalImport: bool,
    ) -> Result<(), &'static str> {
        if overwriteExistingWorkspace && doIncrementalImport {
            return Err("overwrite-existing-genomicsdb-workspace cannot be set to true when genomicsdb-update-workspace-path is set");
        }
        Ok(())
    }

    pub(crate) fn assertAvoidNioConditionsAreValid(
        avoidNio: bool, bypassFeatureReader: bool, headerOverride: bool,
    ) -> Result<(), (&'static str, &'static str)> {
        if !avoidNio {
            return Ok(());
        }
        let missing = match (bypassFeatureReader, headerOverride) {
            (true, true) => return Ok(()),
            (false, false) => "bypass-feature-reader and header",
            (false, true) => "bypass-feature-reader",
            (true, false) => "header",
        };
        Err((missing, "If --avoid-nio is set then --bypass-feature-reader and --header must also be specified."))
    }

    pub(crate) fn assertGVCFHasOnlyOneSample(variantPath: &str, n: i32) -> Result<(), String> {
        if n != 1 {
            return Err(format!("Input GVCF: {variantPath} was expected to contain a single sample but actually contained {n} samples."));
        }
        Ok(())
    }
}

#[cfg(feature = "native-import-cli")]
pub use crate::genomicsdb_import_native_cli::run;

#[cfg(feature = "jvm-free")]
pub(crate) fn initializeIntervalsFromDictionary(
    args: &crate::joint_arguments::JointArguments,
    dictionary: &ruhtsjdk::htsjdk::samtools::SAMSequenceDictionary,
    mergeInputIntervals: bool,
) -> crate::failure::HtsResult<Vec<(String, i32, i32)>> {
    use crate::failure::Failure;
    if args.values("intervals").is_empty() && args.values("exclude-intervals").is_empty() {
        return Err(Failure(2, "No intervals specified".into()));
    }
    let intervals = args.traversal_intervals(dictionary, mergeInputIntervals)?;
    Ok(intervals.into_iter().map(|interval| {
        (interval.getContig().to_owned(), interval.getStart(), interval.getEnd())
    }).collect())
}

#[cfg(feature = "htsjdk-jni")]
use crate::{
    bucket_utils::getPrefetchingWrapperForBuffer,
    gatk_genomicsdb_utils::{
        assertVariantFileIsCompressedAndIndexed, getProtobufVidMappingFromJsonFile,
    },
    io_utils,
    java_stack_trace::{with_close, AtJavaSite, CallerScope, Site},
    reference_types::{exception_if, text, Failure, HtsResult},
    sample_name_map::SampleNameMap,
    simple_interval::SimpleInterval,
};
#[cfg(feature = "htsjdk-jni")]
pub use crate::{
    gatk_genomicsdb_utils::{genomicsDBApppendPaths, genomicsDBGetAbsolutePath},
    io_utils::appendPathToDir,
};
#[cfg(feature = "htsjdk-jni")]
use jni::{
    objects::{JLongArray, JObject, JObjectArray},
    JNIEnv,
};

#[cfg(feature = "htsjdk-jni")]
pub struct HeaderInputs<'a> {
    pub variantPaths: &'a [String],
    pub sampleNameMapFile: Option<&'a str>,
    /// Resolved FeatureInput.toPath() when --header was supplied.
    pub headerOverride: Option<&'a JObject<'a>>,
    pub bypassFeatureReader: bool,
    pub avoidNio: bool,
    pub cloudPrefetchBuffer: i32,
    pub cloudIndexPrefetchBuffer: i32,
    pub getIntervalsFromExistingWorkspace: bool,
    pub workspace: &'a str,
    pub addOutputVCFCommandLine: bool,
    pub command: &'a str,
}
#[cfg(feature = "htsjdk-jni")]
pub struct HeaderMappings<'j> {
    pub sampleNameMap: Option<SampleNameMap>,
    pub mergedHeaderLines: JObject<'j>,
    pub mergedHeaderSequenceDictionary: JObject<'j>,
}
#[cfg(feature = "htsjdk-jni")]
const USER: &str = "org.broadinstitute.hellbender.exceptions.UserException";
#[cfg(feature = "htsjdk-jni")]
const MISSING: &str = "org.broadinstitute.barclay.argparser.CommandLineException$MissingArgument";

#[cfg(feature = "htsjdk-jni")]
fn site(method: &'static str, line: i32) -> Site {
    Site::new(
        "org.broadinstitute.hellbender.tools.genomicsdb.GenomicsDBImport",
        method,
        "GenomicsDBImport.java",
        line,
    )
}
#[cfg(feature = "htsjdk-jni")]
fn init(line: i32) -> Site {
    site("initializeHeaderAndSampleMappings", line)
}
#[cfg(feature = "htsjdk-jni")]
fn failure(code: u8, class: &str, message: impl Into<String>, location: Site) -> Failure {
    let mut frames = vec![location];
    frames.extend(CallerScope::frames());
    Failure(code, message.into()).with_java_trace(class, &frames)
}

#[cfg(feature = "htsjdk-jni")]
pub fn assertVariantPathsOrSampleNameFileWasSpecified(input: &HeaderInputs) -> HtsResult<()> {
    validation::assertVariantPathsOrSampleNameFileWasSpecified(
        input.variantPaths, input.sampleNameMapFile.is_some(), input.getIntervalsFromExistingWorkspace,
    ).map_err(|reason| failure(
        1, MISSING, format!("Argument variant was missing: {reason}"),
        site("assertVariantPathsOrSampleNameFileWasSpecified", 508),
    ))
}
#[cfg(feature = "htsjdk-jni")]
pub fn assertOverwriteWorkspaceAndIncrementalImportMutuallyExclusive(
    overwriteExistingWorkspace: bool,
    doIncrementalImport: bool,
) -> HtsResult<()> {
    validation::assertOverwriteWorkspaceAndIncrementalImportMutuallyExclusive(
        overwriteExistingWorkspace, doIncrementalImport,
    ).map_err(|reason| failure(
        1, "org.broadinstitute.barclay.argparser.CommandLineException", reason,
        site("assertOverwriteWorkspaceAndIncrementalImportMutuallyExclusive", 501),
    ))
}
#[cfg(feature = "htsjdk-jni")]
pub fn assertAvoidNioConditionsAreValid(input: &HeaderInputs) -> HtsResult<()> {
    validation::assertAvoidNioConditionsAreValid(
        input.avoidNio, input.bypassFeatureReader, input.headerOverride.is_some(),
    ).map_err(|(missing, reason)| failure(
        1, MISSING, format!("Argument {missing} was missing: {reason}"),
        site("assertAvoidNioConditionsAreValid", 525),
    ))
}
#[cfg(feature = "htsjdk-jni")]
pub fn assertGVCFHasOnlyOneSample(
    env: &mut JNIEnv,
    variantPath: &str,
    header: &JObject,
) -> HtsResult<()> {
    let n = env.call_method(header, "getNGenotypeSamples", "()I", &[])?.i()?;
    validation::assertGVCFHasOnlyOneSample(variantPath, n)
        .map_err(|message| failure(2, USER, message, site("assertGVCFHasOnlyOneSample", 659)))
}
#[cfg(feature = "htsjdk-jni")]
fn caused(
    env: &mut JNIEnv,
    message: String,
    cause: &JObject,
    at: impl Into<Option<Site>>,
    throw: Site,
) -> HtsResult<Failure> {
    crate::user_exception::file_error(
        env,
        "org/broadinstitute/hellbender/exceptions/UserException",
        message,
        cause,
        at,
        throw,
    )
}
#[cfg(feature = "htsjdk-jni")]
pub fn getHeaderFromPath<'j>(
    env: &mut JNIEnv<'j>,
    variantPath: &JObject,
    input: &HeaderInputs,
) -> HtsResult<JObject<'j>> {
    let frame = |line| site("getHeaderFromPath", line);
    let absolute = env
        .call_method(variantPath, "toAbsolutePath", "()Ljava/nio/file/Path;", &[])?
        .l()?;
    let uri = env
        .call_method(absolute, "toUri", "()Ljava/net/URI;", &[])?
        .l()?;
    let name = env
        .call_method(&uri, "toString", "()Ljava/lang/String;", &[])?
        .l()?;
    let header = (|| -> HtsResult<JObject<'j>> {
        let codec = env
            .new_object("htsjdk/variant/vcf/VCFCodec", "()V", &[])
            .at(env, frame(646))?;
        let data = getPrefetchingWrapperForBuffer(env, input.cloudPrefetchBuffer)
            .at_pending(env, frame(647))?;
        let index = getPrefetchingWrapperForBuffer(env, input.cloudIndexPrefetchBuffer)
            .at_pending(env, frame(648))?;
        let reader = env.call_static_method(
            "htsjdk/tribble/AbstractFeatureReader",
            "getFeatureReader",
            "(Ljava/lang/String;Ljava/lang/String;Lhtsjdk/tribble/FeatureCodec;ZLjava/util/function/Function;Ljava/util/function/Function;)Lhtsjdk/tribble/AbstractFeatureReader;",
            &[
                (&name).into(),
                (&JObject::null()).into(),
                (&codec).into(),
                false.into(),
                (&data).into(),
                (&index).into(),
            ],
        ).at(env,frame(646))?.l()?;
        with_close(env, &reader, (frame(650), frame(646)), |env| {
            Ok(env
                .call_method(&reader, "getHeader", "()Ljava/lang/Object;", &[])
                .at(env, frame(649))?
                .l()?)
        })
    })();
    match header {
        Ok(header) => Ok(header),
        Err(error) => {
            let Some(cause) = exception_if(env, "java/io/IOException")? else {
                return Err(error);
            };
            let uri = env
                .call_method(variantPath, "toUri", "()Ljava/net/URI;", &[])?
                .l()?;
            let name = text(env, &uri, "toString")?;
            // Both .at() and with_close already attach the call site to the IOException.
            Err(caused(
                env,
                format!("Error while reading vcf header from {name}"),
                &cause,
                None,
                frame(651),
            )?)
        }
    }
}

#[cfg(feature = "htsjdk-jni")]
fn copyHeader<'j>(
    env: &mut JNIEnv<'j>,
    path: &JObject,
    input: &HeaderInputs,
    line: i32,
) -> HtsResult<(JObject<'j>, JObject<'j>)> {
    let _scope = CallerScope::enter(&[init(line)]);
    let header = getHeaderFromPath(env, path, input).at_pending(env, init(line))?;
    let metadata = env
        .call_method(&header, "getMetaDataInInputOrder", "()Ljava/util/Set;", &[])?
        .l()?;
    let lines = env.new_object(
        "java/util/LinkedHashSet",
        "(Ljava/util/Collection;)V",
        &[(&metadata).into()],
    )?;
    let dict = env
        .call_method(
            header,
            "getSequenceDictionary",
            "()Lhtsjdk/samtools/SAMSequenceDictionary;",
            &[],
        )?
        .l()?;
    Ok((lines, dict))
}

#[cfg(feature = "htsjdk-jni")]
fn addVariant(
    env: &mut JNIEnv,
    path: &str,
    input: &HeaderInputs,
    map: &mut SampleNameMap,
    headers: &JObject,
) -> HtsResult<()> {
    let variant = io_utils::getPath(env, path)?;
    if input.bypassFeatureReader {
        let _scope = CallerScope::enter(&[
            init(568),
            Site::new(
                "org.broadinstitute.hellbender.tools.genomicsdb.GATKGenomicsDBUtils",
                "assertVariantFileIsCompressedAndIndexed",
                "GATKGenomicsDBUtils.java",
                344,
            ),
        ]);
        assertVariantFileIsCompressedAndIndexed(env, &variant, &JObject::null())?;
    }
    let header = {
        let _scope = CallerScope::enter(&[init(570)]);
        getHeaderFromPath(env, &variant, input).at_pending(env, init(570))?
    };
    if header.is_null() {
        let message = format!(
            "Null header was found in {}.",
            text(env, &variant, "toString")?
        );
        env.throw_new("java/lang/IllegalStateException", message)?;
        let utils = Site::new(
            "org.broadinstitute.hellbender.utils.Utils",
            "validate",
            "Utils.java",
            814,
        );
        let error = utils.propagates(env, jni::errors::Error::JavaException);
        return Err(init(571).propagates(env, error));
    }
    {
        let _scope = CallerScope::enter(&[init(572)]);
        assertGVCFHasOnlyOneSample(env, path, &header)?;
    }
    env.call_method(headers, "add", "(Ljava/lang/Object;)Z", &[(&header).into()])?;
    let names = env
        .call_method(header, "getGenotypeSamples", "()Ljava/util/List;", &[])?
        .l()?;
    let value = env
        .call_method(names, "get", "(I)Ljava/lang/Object;", &[0.into()])?
        .l()?;
    let sample = text(env, &value, "toString")?;
    let raw = env.new_string(path)?;
    let uri = match env.new_object("java/net/URI", "(Ljava/lang/String;)V", &[(&raw).into()]) {
        Ok(uri) => uri,
        Err(error) => {
            let Some(cause) = exception_if(env, "java/net/URISyntaxException")? else {
                return Err(error.into());
            };
            let message = format!("Malformed URI {}", text(env, &cause, "getMessage")?);
            return Err(caused(env, message, &cause, init(577), init(579))?);
        }
    };
    let _scope = CallerScope::enter(&[init(577)]);
    map.addSample(env, Some(&sample), &uri)
}

#[cfg(feature = "htsjdk-jni")]
fn workspaceDictionary<'j>(env: &mut JNIEnv<'j>, workspace: &str) -> HtsResult<JObject<'j>> {
    let name = appendPathToDir(env, workspace, "vcfheader.vcf")?;
    {
        let _scope = CallerScope::enter(&[
            init(615),
            Site::new(
                "org.broadinstitute.hellbender.utils.io.IOUtils",
                "assertPathsAreReadable",
                "IOUtils.java",
                870,
            ),
        ]);
        let path = io_utils::getPath(env, &name)?;
        io_utils::assertFileIsReadable(env, &path)?;
    }
    let raw = env.new_string(name)?;
    let contents = env
        .call_static_method(
            "org/genomicsdb/GenomicsDBUtils",
            "readEntireFile",
            "(Ljava/lang/String;)Ljava/lang/String;",
            &[(&raw).into()],
        )
        .at(env, init(616))?
        .l()?;
    let file = io_utils::createTempFile(env, "tempheader", ".vcf")?;
    let path = env
        .call_method(&file, "toPath", "()Ljava/nio/file/Path;", &[])?
        .l()?;
    let opts = env.new_object_array(0, "java/nio/file/OpenOption", JObject::null())?;
    if let Err(error)=env.call_static_method("java/nio/file/Files","writeString","(Ljava/nio/file/Path;Ljava/lang/CharSequence;[Ljava/nio/file/OpenOption;)Ljava/nio/file/Path;",&[(&path).into(),(&contents).into(),(&opts).into()]){
        let Some(cause)=exception_if(env,"java/io/IOException")? else{return Err(error.into())};
        return Err(caused(env,"Unable to create temporary header file to get sequence dictionary".into(),&cause,init(619),init(622))?)
    }
    Ok(env
        .call_static_method(
            "htsjdk/variant/vcf/VCFFileReader",
            "getSequenceDictionary",
            "(Ljava/io/File;)Lhtsjdk/samtools/SAMSequenceDictionary;",
            &[(&file).into()],
        )
        .at(env, init(620))?
        .l()?)
}

#[cfg(feature = "htsjdk-jni")]
pub fn initializeHeaderAndSampleMappings<'j>(
    env: &mut JNIEnv<'j>,
    input: &HeaderInputs,
) -> HtsResult<HeaderMappings<'j>> {
    let (map, lines, dict) = if !input.variantPaths.is_empty() {
        let headers = env.new_object(
            "java/util/ArrayList",
            "(I)V",
            &[(input.variantPaths.len() as i32).into()],
        )?;
        let mut map = SampleNameMap::new(env)?;
        // With -V and --header the original does not visit the input list.
        let (lines, dict) = if let Some(path) = input.headerOverride {
            copyHeader(env, path, input, 585)?
        } else {
            for path in input.variantPaths {
                env.with_local_frame(96, |env| addVariant(env, path, input, &mut map, &headers))?;
            }
            let lines = env
                .call_static_method(
                    "htsjdk/variant/vcf/VCFUtils",
                    "smartMergeHeaders",
                    "(Ljava/util/Collection;Z)Ljava/util/Set;",
                    &[(&headers).into(), true.into()],
                )
                .at(env, init(582))?
                .l()?;
            let header = env.new_object(
                "htsjdk/variant/vcf/VCFHeader",
                "(Ljava/util/Set;)V",
                &[(&lines).into()],
            )?;
            let dict = env
                .call_method(
                    header,
                    "getSequenceDictionary",
                    "()Lhtsjdk/samtools/SAMSequenceDictionary;",
                    &[],
                )?
                .l()?;
            (lines, dict)
        };
        (Some(map), lines, dict)
    } else if let Some(name) = input.sampleNameMapFile {
        let map = {
            let _scope = CallerScope::enter(&[init(597)]);
            let path = io_utils::getPath(env, name)?;
            SampleNameMap::from_path_checked(
                env,
                &path,
                input.bypassFeatureReader && !input.avoidNio,
            )?
        };
        // TreeMap.firstKey() yields exactly the first entry's key, independent of TSV order.
        let key = env
            .call_method(
                map.getSampleNameToVcfPath(),
                "firstKey",
                "()Ljava/lang/Object;",
                &[],
            )?
            .l()?;
        let (lines, dict) = if let Some(path) = input.headerOverride {
            copyHeader(env, path, input, 607)?
        } else {
            let name = text(env, &key, "toString")?;
            let path = map.getVCFForSampleAsPath(env, &name)?;
            copyHeader(env, &path, input, 605)?
        };
        (Some(map), lines, dict)
    } else if input.getIntervalsFromExistingWorkspace {
        (
            None,
            JObject::null(),
            workspaceDictionary(env, input.workspace)?,
        )
    } else {
        return Err(failure(2,USER,"variant or sample-name-map must be specified unless output-interval-list-to-file is specified",init(625)));
    };
    if !lines.is_null() {
        let defaults = crate::gatk_tool::getDefaultToolVCFHeaderLines(
            env,
            input.addOutputVCFCommandLine,
            "GenomicsDBImport",
            input.command,
        )?;
        env.call_method(
            &lines,
            "addAll",
            "(Ljava/util/Collection;)Z",
            &[(&defaults).into()],
        )?;
    }
    if dict.is_null() {
        return Err(failure(2,USER,"The merged vcf header has no sequence dictionary. Please provide a header that contains a sequence dictionary.",init(632)));
    }
    if let Some(map) = &map {
        if map.indicesSpecified(env)? && input.bypassFeatureReader {
            return Err(failure(2,USER,"Indices were specified for some VCFs in the sample name map file, but --bypass-feature-reader was also specified. Specifying explicit indices is not supported when running with --bypass-feature-reader",init(638)));
        }
    }
    Ok(HeaderMappings {
        sampleNameMap: map,
        mergedHeaderLines: lines,
        mergedHeaderSequenceDictionary: dict,
    })
}

#[cfg(feature = "htsjdk-jni")]
const UTILS: &str = "org/genomicsdb/GenomicsDBUtils";
#[cfg(feature = "htsjdk-jni")]
const PARTITION: &str = "org/genomicsdb/model/GenomicsDBImportConfiguration$Partition";
#[cfg(feature = "htsjdk-jni")]
const COLUMN: &str = "org/genomicsdb/model/Coordinates$GenomicsDBColumn";
#[cfg(feature = "htsjdk-jni")]
const POSITION: &str = "org/genomicsdb/model/Coordinates$ContigPosition";
#[cfg(feature = "htsjdk-jni")]
const ARRAY_COLUMN_BOUNDS_START: usize = 0;
#[cfg(feature = "htsjdk-jni")]
const ARRAY_COLUMN_BOUNDS_END: usize = 1;

#[cfg(feature = "htsjdk-jni")]
fn new_builder<'j>(env: &mut JNIEnv<'j>, kind: &str) -> HtsResult<JObject<'j>> {
    Ok(env
        .call_static_method(kind, "newBuilder", format!("()L{kind}$Builder;"), &[])?
        .l()?)
}
#[cfg(feature = "htsjdk-jni")]
fn build<'j>(env: &mut JNIEnv<'j>, builder: &JObject, kind: &str) -> HtsResult<JObject<'j>> {
    Ok(env
        .call_method(builder, "build", format!("()L{kind};"), &[])?
        .l()?)
}
#[cfg(feature = "htsjdk-jni")]
fn arrays<'j>(env: &mut JNIEnv<'j>, workspace: &JObject) -> HtsResult<JObjectArray<'j>> {
    Ok(JObjectArray::from(
        env.call_static_method(
            UTILS,
            "listGenomicsDBArrays",
            "(Ljava/lang/String;)[Ljava/lang/String;",
            &[workspace.into()],
        )?
        .l()?,
    ))
}
#[cfg(feature = "htsjdk-jni")]
fn bounds(env: &mut JNIEnv, workspace: &JObject, partition: &JObject) -> HtsResult<[i64; 2]> {
    let values = JLongArray::from(
        env.call_static_method(
            UTILS,
            "getArrayColumnBounds",
            "(Ljava/lang/String;Ljava/lang/String;)[J",
            &[workspace.into(), partition.into()],
        )?
        .l()?,
    );
    let mut pair = [0; 2];
    let values = env.auto_local(values);
    env.get_long_array_region(&*values, 0, &mut pair)?;
    Ok(pair)
}
#[cfg(feature = "htsjdk-jni")]
fn createPartitionWithBeginAndEnd<'j>(
    env: &mut JNIEnv<'j>,
    workspace: &JObject,
    begin: &JObject,
    end: &JObject,
) -> HtsResult<JObject<'j>> {
    let builder = new_builder(env, PARTITION)?;
    for (method, column) in [("setBegin", begin), ("setEnd", end)] {
        env.call_method(
            &builder,
            method,
            format!("(L{COLUMN};)L{PARTITION}$Builder;"),
            &[column.into()],
        )?;
    }
    env.call_method(
        &builder,
        "setWorkspace",
        format!("(Ljava/lang/String;)L{PARTITION}$Builder;"),
        &[workspace.into()],
    )?;
    env.call_method(
        &builder,
        "setGenerateArrayNameFromPartitionBounds",
        format!("(Z)L{PARTITION}$Builder;"),
        &[true.into()],
    )?;
    build(env, &builder, PARTITION)
}
#[cfg(feature = "htsjdk-jni")]
fn tiledb_column<'j>(env: &mut JNIEnv<'j>, value: i64) -> HtsResult<JObject<'j>> {
    let builder = new_builder(env, COLUMN)?;
    env.call_method(
        &builder,
        "setTiledbColumn",
        format!("(J)L{COLUMN}$Builder;"),
        &[value.into()],
    )?;
    build(env, &builder, COLUMN)
}
#[cfg(feature = "htsjdk-jni")]
fn contig_column<'j>(
    env: &mut JNIEnv<'j>,
    position: &JObject,
    value: i32,
) -> HtsResult<JObject<'j>> {
    env.call_method(
        position,
        "setPosition",
        format!("(J)L{POSITION}$Builder;"),
        &[i64::from(value).into()],
    )?;
    let point = build(env, position, POSITION)?;
    let builder = new_builder(env, COLUMN)?;
    env.call_method(
        &builder,
        "setContigPosition",
        format!("(L{POSITION};)L{COLUMN}$Builder;"),
        &[(&point).into()],
    )?;
    build(env, &builder, COLUMN)
}

/// Return the release List<Partition> consumed by addAllColumnPartitions.
#[cfg(feature = "htsjdk-jni")]
pub fn generatePartitionListFromWorkspace<'j>(
    env: &mut JNIEnv<'j>,
    workspace: &str,
) -> HtsResult<JObject<'j>> {
    let path = env.new_string(workspace)?;
    let partitions = arrays(env, &path)?;
    // Only this path sorts the array names, using the JDK's UTF-16 ordering.
    env.call_static_method(
        "java/util/Arrays",
        "sort",
        "([Ljava/lang/Object;)V",
        &[(&partitions).into()],
    )?;
    let result = env.new_object("java/util/ArrayList", "()V", &[])?;
    for i in 0..env.get_array_length(&partitions)? {
        env.with_local_frame(24, |env| -> HtsResult<()> {
            let name = env.get_object_array_element(&partitions, i)?;
            let offsets = bounds(env, &path, &name)?;
            let begin = tiledb_column(env, offsets[ARRAY_COLUMN_BOUNDS_START])?;
            let end = tiledb_column(env, offsets[ARRAY_COLUMN_BOUNDS_END])?;
            let partition = createPartitionWithBeginAndEnd(env, &path, &begin, &end)?;
            env.call_method(
                &result,
                "add",
                "(Ljava/lang/Object;)Z",
                &[(&partition).into()],
            )?;
            Ok(())
        })?;
    }
    Ok(result)
}
/// Construct the release partitions in the original traversal interval order.
#[cfg(feature = "htsjdk-jni")]
pub fn generatePartitionListFromIntervals<'j>(
    env: &mut JNIEnv<'j>,
    workspace: &str,
    intervals: &[SimpleInterval],
) -> HtsResult<JObject<'j>> {
    let path = env.new_string(workspace)?;
    let result = env.new_object("java/util/ArrayList", "()V", &[])?;
    for interval in intervals {
        env.with_local_frame(32, |env| -> HtsResult<()> {
            let position = new_builder(env, POSITION)?;
            let contig = env.new_string(interval.getContig())?;
            env.call_method(
                &position,
                "setContig",
                format!("(Ljava/lang/String;)L{POSITION}$Builder;"),
                &[(&contig).into()],
            )?;
            let begin = contig_column(env, &position, interval.getStart())?;
            let end = contig_column(env, &position, interval.getEnd())?;
            let partition = createPartitionWithBeginAndEnd(env, &path, &begin, &end)?;
            env.call_method(
                &result,
                "add",
                "(Ljava/lang/Object;)Z",
                &[(&partition).into()],
            )?;
            Ok(())
        })?;
    }
    Ok(result)
}
#[cfg(feature = "htsjdk-jni")]
fn interval(contig: &str, start: i32, end: i32) -> HtsResult<SimpleInterval> {
    SimpleInterval::new(Some(contig), start, end).map_err(|e| Failure(3, e.to_string()))
}
/// A merged array covers complete contigs. Test the contig's first column
/// against both inclusive bounds, preserving array order and VID order.
#[cfg(feature = "htsjdk-jni")]
pub fn generateIntervalListFromVidMap(
    env: &mut JNIEnv,
    workspace: &str,
    vidMapJSONFile: &str,
) -> HtsResult<Vec<SimpleInterval>> {
    let vid = match getProtobufVidMappingFromJsonFile(env, vidMapJSONFile) {
        Ok(vid) => vid,
        Err(error) => {
            if exception_if(env, "java/io/IOException")?.is_some() {
                return Err(Failure(2,format!("Could not get vid map protobuf from file:{vidMapJSONFile}. Is the workspace corrupted?")));
            }
            return Err(error);
        }
    };
    let path = env.new_string(workspace)?;
    let partitions = arrays(env, &path)?;
    let contigs = env
        .call_method(vid, "getContigsList", "()Ljava/util/List;", &[])?
        .l()?;
    let count = env.call_method(&contigs, "size", "()I", &[])?.i()?;
    let mut result = Vec::new();
    for i in 0..env.get_array_length(&partitions)? {
        let name = env.get_object_array_element(&partitions, i)?;
        let name = env.auto_local(name);
        let offsets = bounds(env, &path, &name)?;
        for j in 0..count {
            env.with_local_frame(8, |env| -> HtsResult<()> {
                let chromosome = env
                    .call_method(&contigs, "get", "(I)Ljava/lang/Object;", &[j.into()])?
                    .l()?;
                let offset = env
                    .call_method(&chromosome, "getTiledbColumnOffset", "()J", &[])?
                    .j()?;
                if offset >= offsets[ARRAY_COLUMN_BOUNDS_START]
                    && offset <= offsets[ARRAY_COLUMN_BOUNDS_END]
                {
                    let name = text(env, &chromosome, "getName")?;
                    let length = env.call_method(&chromosome, "getLength", "()J", &[])?.j()?;
                    let end = env
                        .call_static_method(
                            "java/lang/Math",
                            "toIntExact",
                            "(J)I",
                            &[length.into()],
                        )?
                        .i()?;
                    result.push(interval(&name, 1, end)?);
                }
                Ok(())
            })?;
        }
    }
    Ok(result)
}
/// Ignore non-triplet array names, e.g. the numeric names of merged arrays.
/// An empty result is the signal to fall back to generateIntervalListFromVidMap.
#[cfg(feature = "htsjdk-jni")]
pub fn generateIntervalListFromWorkspace(
    env: &mut JNIEnv,
    workspace: &str,
) -> HtsResult<Vec<SimpleInterval>> {
    let path = env.new_string(workspace)?;
    let partitions = arrays(env, &path)?;
    let delimiter = env
        .get_static_field(
            "org/genomicsdb/Constants",
            "CHROMOSOME_FOLDER_DELIMITER_SYMBOL_REGEX",
            "Ljava/lang/String;",
        )?
        .l()?;
    let mut result = Vec::new();
    for i in 0..env.get_array_length(&partitions)? {
        env.with_local_frame(12, |env| -> HtsResult<()> {
            let name = env.get_object_array_element(&partitions, i)?;
            let fields = JObjectArray::from(
                env.call_method(
                    name,
                    "split",
                    "(Ljava/lang/String;)[Ljava/lang/String;",
                    &[(&delimiter).into()],
                )?
                .l()?,
            );
            if env.get_array_length(&fields)? != 3 {
                return Ok(());
            }
            let contig = env.get_object_array_element(&fields, 0)?;
            let contig = text(env, &contig, "toString")?;
            let mut parse = |index| -> HtsResult<i32> {
                let value = env.get_object_array_element(&fields, index)?;
                Ok(env
                    .call_static_method(
                        "java/lang/Integer",
                        "parseInt",
                        "(Ljava/lang/String;)I",
                        &[(&value).into()],
                    )?
                    .i()?)
            };
            result.push(interval(&contig, parse(1)?, parse(2)?)?);
            Ok(())
        })?;
    }
    Ok(result)
}
/// Write the same Picard interval_list using the caller's best dictionary.
#[cfg(feature = "htsjdk-jni")]
pub fn writeIntervalListToFile(
    env: &mut JNIEnv,
    dictionary: &JObject,
    intervals: &[SimpleInterval],
    intervalListOutputPathString: &str,
) -> HtsResult<()> {
    let list = env.new_object(
        "htsjdk/samtools/util/IntervalList",
        "(Lhtsjdk/samtools/SAMSequenceDictionary;)V",
        &[dictionary.into()],
    )?;
    for loc in intervals {
        env.with_local_frame(6, |env| -> HtsResult<()> {
            let name = env.new_string(loc.getContig())?;
            let entry = env.new_object(
                "htsjdk/samtools/util/Interval",
                "(Ljava/lang/String;II)V",
                &[(&name).into(), loc.getStart().into(), loc.getEnd().into()],
            )?;
            env.call_method(
                &list,
                "add",
                "(Lhtsjdk/samtools/util/Interval;)V",
                &[(&entry).into()],
            )?;
            Ok(())
        })?;
    }
    let path = crate::io_utils::getPath(env, intervalListOutputPathString)?;
    env.call_method(list, "write", "(Ljava/nio/file/Path;)V", &[(&path).into()])?;
    Ok(())
}

// GenomicsDBImport.onStartup determines the mode before validating the inputs.
#[cfg(feature = "htsjdk-jni")]
const LOGGER: &str = "org.broadinstitute.hellbender.tools.genomicsdb.GenomicsDBImport";
#[cfg(feature = "htsjdk-jni")]
const CREATE_ERROR: &str = "org.broadinstitute.hellbender.tools.genomicsdb.GenomicsDBImport$UnableToCreateGenomicsDBWorkspace";
#[cfg(feature = "htsjdk-jni")]
const INTERVAL_LIST_SIZE_WARNING_THRESHOLD: usize = 100;

#[cfg(feature = "htsjdk-jni")]
pub struct WorkspaceMode<'a> {
    pub workspace: &'a str,
    pub doIncrementalImport: bool,
    pub getIntervalsFromExistingWorkspace: bool,
    pub intervalListOutputPathString: Option<&'a str>,
}

#[cfg(feature = "htsjdk-jni")]
pub struct WorkspacePaths {
    pub workspaceDir: String,
    pub vidMapJSONFile: String,
    pub callsetMapJSONFile: String,
    pub vcfHeaderFile: String,
}

#[cfg(feature = "htsjdk-jni")]
pub fn initializeWorkspaceAndToolMode<'a>(
    env: &mut JNIEnv,
    workspace: &'a str,
    incrementalImportWorkspace: Option<&'a str>,
    intervalListOutputPathString: Option<&'a str>,
    useGcsHdfsConnector: bool,
) -> HtsResult<WorkspaceMode<'a>> {
    let update = incrementalImportWorkspace.filter(|path| !path.is_empty());
    if useGcsHdfsConnector {
        env.call_static_method(UTILS, "useGcsHdfsConnector", "(Z)V", &[true.into()])?;
    }
    Ok(WorkspaceMode {
        workspace: update.unwrap_or(workspace),
        doIncrementalImport: update.is_some(),
        getIntervalsFromExistingWorkspace: update.is_some()
            && intervalListOutputPathString.is_some_and(|path| !path.is_empty()),
        intervalListOutputPathString,
    })
}

#[cfg(feature = "htsjdk-jni")]
pub fn overwriteCreateOrCheckWorkspace(
    env: &mut JNIEnv,
    mode: &WorkspaceMode,
    overwriteExistingWorkspace: bool,
) -> HtsResult<String> {
    let workspace = mode.workspace;
    let workspaceDir = genomicsDBGetAbsolutePath(env, workspace)?;
    let path = env.new_string(&workspaceDir)?;
    // Leave creation, overwrite and workspace identity checks to TileDB.
    let code = env
        .call_static_method(
            UTILS,
            "createTileDBWorkspace",
            "(Ljava/lang/String;Z)I",
            &[(&path).into(), overwriteExistingWorkspace.into()],
        )?
        .i()?;
    let location = |line| site("overwriteCreateOrCheckWorkspace", line);
    let unable = |suffix: &str, line| {
        failure(
            2,
            CREATE_ERROR,
            format!("Error creating GenomicsDB workspace: {workspace}{suffix}"),
            location(line),
        )
    };
    match code {
        -1 => Err(unable(" already exists and is not a directory", 1047)),
        n if n < 0 => Err(unable("", 1049)),
        1 if !overwriteExistingWorkspace => {
            if mode.doIncrementalImport {
                Ok(workspaceDir)
            } else {
                Err(unable(" already exists", 1054))
            }
        }
        _ if mode.doIncrementalImport => Err(failure(
            2,
            USER,
            "We require an existing valid workspace when incremental import is set",
            location(1058),
        )),
        _ => Ok(workspaceDir),
    }
}

/// The workspace part of onTraversalStart. The caller starts any reader pool
/// after these paths and log messages are ready.
#[cfg(feature = "htsjdk-jni")]
pub fn onTraversalStart(
    env: &mut JNIEnv,
    mode: &WorkspaceMode,
    overwriteExistingWorkspace: bool,
) -> HtsResult<WorkspacePaths> {
    use crate::genomicsdb_constants::{
        DEFAULT_CALLSETMAP_FILE_NAME, DEFAULT_VCFHEADER_FILE_NAME, DEFAULT_VIDMAP_FILE_NAME,
    };
    let workspaceDir = {
        let _caller = CallerScope::enter(&[site("onTraversalStart", 680)]);
        overwriteCreateOrCheckWorkspace(env, mode, overwriteExistingWorkspace)?
    };
    let vidMapJSONFile = genomicsDBApppendPaths(env, &workspaceDir, DEFAULT_VIDMAP_FILE_NAME)?;
    let callsetMapJSONFile =
        genomicsDBApppendPaths(env, &workspaceDir, DEFAULT_CALLSETMAP_FILE_NAME)?;
    let vcfHeaderFile = genomicsDBApppendPaths(env, &workspaceDir, DEFAULT_VCFHEADER_FILE_NAME)?;
    let mut info = |message: String| crate::logging_utils::log(env, LOGGER, "info", &message);
    if mode.getIntervalsFromExistingWorkspace {
        info(format!(
            "Interval file list will be written out to {}",
            mode.intervalListOutputPathString.unwrap_or("null")
        ))?;
    } else if mode.doIncrementalImport {
        info(format!(
            "Callset Map JSON file will be re-written to {callsetMapJSONFile}"
        ))?;
        info(format!(
            "Incrementally importing to workspace - {workspaceDir}"
        ))?;
    } else {
        info(format!(
            "Vid Map JSON file will be written to {vidMapJSONFile}"
        ))?;
        info(format!(
            "Callset Map JSON file will be written to {callsetMapJSONFile}"
        ))?;
        info(format!(
            "Complete VCF Header will be written to {vcfHeaderFile}"
        ))?;
        info(format!("Importing to workspace - {workspaceDir}"))?;
    }
    Ok(WorkspacePaths {
        workspaceDir,
        vidMapJSONFile,
        callsetMapJSONFile,
        vcfHeaderFile,
    })
}

#[cfg(feature = "htsjdk-jni")]
pub fn getBestAvailableSequenceDictionary<'a, 'j>(
    mergedHeaderSequenceDictionary: &'a JObject<'j>,
    fallback: &'a JObject<'j>,
) -> &'a JObject<'j> {
    if mergedHeaderSequenceDictionary.is_null() {
        fallback
    } else {
        mergedHeaderSequenceDictionary
    }
}

#[cfg(feature = "htsjdk-jni")]
pub fn transformTraversalIntervals(
    env: &mut JNIEnv,
    intervals: Vec<SimpleInterval>,
    dictionary: &JObject,
    mergeInputIntervals: bool,
) -> HtsResult<Vec<SimpleInterval>> {
    if mergeInputIntervals {
        crate::interval_utils::getSpanningIntervals(env, &intervals, dictionary)
    } else {
        Ok(intervals)
    }
}

// Entry point for the tool's onStartup, before GATKTool initializes traversal.
#[cfg(feature = "htsjdk-jni")]
pub(crate) fn initializeIntervals<S: crate::interval_argument_collection::IntervalString>(
    env: &mut JNIEnv,
    mode: &WorkspaceMode,
    args: &crate::interval_argument_collection::IntervalArgumentCollection<S>,
    dictionary: &JObject,
    mergeInputIntervals: bool,
) -> HtsResult<Vec<SimpleInterval>> {
    if mode.getIntervalsFromExistingWorkspace || mode.doIncrementalImport {
        if args.intervalsSpecified() {
            crate::logging_utils::log(
                env,
                LOGGER,
                "warn",
                concat!(
                    "genomicsdb-update-workspace-path was set, so ignoring specified intervals.",
                    "The tool will use the intervals specified by the initial import"
                ),
            )?;
        }
        return generateIntervalListFromWorkspace(env, mode.workspace);
    }
    let location = |line| site("initializeIntervals", line);
    if !args.intervalsSpecified() {
        return Err(failure(2, USER, "No intervals specified", location(1108)));
    }
    if dictionary.is_null() {
        return Err(failure(
            2,
            USER,
            concat!(
                "We require at least one input source that ",
                "has a sequence dictionary (reference or reads) when intervals are specified"
            ),
            location(1088),
        ));
    }
    let locs = {
        let _caller = CallerScope::enter(&[
            location(1093),
            crate::interval_argument_collection::site("getIntervals", 111),
        ]);
        args.getIntervals(env, dictionary)?
    };
    let intervals =
        crate::interval_utils::convertGenomeLocsToSimpleIntervals(env, locs, dictionary)?;
    if !mergeInputIntervals && intervals.len() > INTERVAL_LIST_SIZE_WARNING_THRESHOLD {
        crate::logging_utils::log(env,LOGGER,"warn",&format!(concat!(
          "A large number of intervals were specified. Using more than {} intervals in a single import is not recommended and can cause performance to suffer. ",
          "If GVCF data only exists within those intervals, performance can be improved by aggregating intervals with the merge-input-intervals argument."
        ),INTERVAL_LIST_SIZE_WARNING_THRESHOLD))?;
    }
    transformTraversalIntervals(env, intervals, dictionary, mergeInputIntervals)
}

#[cfg(feature = "htsjdk-jni")]
pub fn assertIntervalsCoverEntireContigs(
    env: &mut JNIEnv,
    importer: &JObject,
    intervals: &[SimpleInterval],
) -> HtsResult<()> {
    let location = |line| site("assertIntervalsCoverEntireContigs", line);
    let vid = env
        .call_method(
            importer,
            "getProtobufVidMapping",
            "()Lorg/genomicsdb/model/GenomicsDBVidMapProto$VidMappingPB;",
            &[],
        )?
        .l()?;
    if vid.is_null() {
        return Err(failure(
            2,
            USER,
            "Could not get protobuf vid mappping object from GenomicsDBImporter",
            location(535),
        ));
    }
    let list = env
        .call_method(vid, "getContigsList", "()Ljava/util/List;", &[])?
        .l()?;
    let count = env.call_method(&list, "size", "()I", &[])?.i()?;
    let mut lengths = std::collections::HashMap::with_capacity(count as usize);
    for i in 0..count {
        env.with_local_frame(6, |env| -> HtsResult<()> {
            let chr = env
                .call_method(&list, "get", "(I)Ljava/lang/Object;", &[i.into()])?
                .l()?;
            let name = text(env, &chr, "getName")?;
            let length = env.call_method(&chr, "getLength", "()J", &[])?.j()?;
            if lengths.insert(name.clone(), length).is_some() {
                return Err(failure(
                    3,
                    "java.lang.IllegalStateException",
                    format!("Duplicate key {name}"),
                    location(538),
                ));
            }
            Ok(())
        })?;
    }
    for region in intervals {
        let name = region.getContig();
        let start = region.getStart();
        let end = region.getEnd();
        let length = lengths.get(name).copied().ok_or_else(||failure(3,"java.lang.NullPointerException",
            "Cannot invoke \"org.genomicsdb.model.GenomicsDBVidMapProto$Chromosome.getLength()\" because \"vidContig\" is null",location(541)))?;
        if start != 1 || i64::from(end) < length {
            return Err(failure(2,USER,format!(
              "--merge-contigs-into-num-partitions requires that entire contigs be specified for input intervals. Input interval contained: Contig:{name}, Start:{start}, End:{end} while reference contig was: Contig:{name}, Start:1, End:{length}"
            ),location(547)));
        }
    }
    Ok(())
}

/// Inputs after argument parsing. A header override is the Path resolved
/// by FeatureInput.toPath(). The workspace mode is resolved once per run.
#[cfg(feature = "htsjdk-jni")]
pub struct GenomicsDBImport<'a> {
    pub workspace: &'a str,
    pub incrementalImportWorkspace: Option<&'a str>,
    pub intervalListOutputPathString: Option<&'a str>,
    pub variantPaths: &'a [String],
    pub sampleNameMapFile: Option<&'a str>,
    pub headerOverride: Option<&'a JObject<'a>>,
    pub overwriteExistingWorkspace: bool,
    pub useGcsHdfsConnector: bool,
    pub bypassFeatureReader: bool,
    pub avoidNio: bool,
    pub cloudPrefetchBuffer: i32,
    pub cloudIndexPrefetchBuffer: i32,
    pub mergeInputIntervals: bool,
    pub doConsolidation: bool,
    pub sharedPosixFSOptimizations: bool,
    pub validateSampleToReaderMap: bool,
    pub vcfBufferSizePerSample: i64,
    pub segmentSize: i64,
    pub vcfInitializerThreads: i32,
    pub batchSize: i32,
    pub maxNumIntervalsToImportInParallel: i32,
    pub mergeContigsIntoNumPartitions: i32,
    pub addOutputVCFCommandLine: bool,
    pub command: &'a str,
}

#[cfg(feature = "htsjdk-jni")]
impl Default for GenomicsDBImport<'_> {
    fn default() -> Self {
        Self {
            workspace: "",
            incrementalImportWorkspace: None,
            intervalListOutputPathString: None,
            variantPaths: &[],
            sampleNameMapFile: None,
            headerOverride: None,
            overwriteExistingWorkspace: false,
            useGcsHdfsConnector: false,
            bypassFeatureReader: false,
            avoidNio: false,
            cloudPrefetchBuffer: 0,
            cloudIndexPrefetchBuffer: 0,
            mergeInputIntervals: false,
            doConsolidation: false,
            sharedPosixFSOptimizations: false,
            validateSampleToReaderMap: false,
            vcfBufferSizePerSample: 16 * 1024,
            segmentSize: 1048576,
            vcfInitializerThreads: 1,
            batchSize: 0,
            maxNumIntervalsToImportInParallel: 1,
            mergeContigsIntoNumPartitions: 0,
            addOutputVCFCommandLine: true,
            command: "",
        }
    }
}

#[cfg(feature = "htsjdk-jni")]
struct ImportState<'a, 'j> {
    mode: WorkspaceMode<'a>,
    headers: HeaderMappings<'j>,
    intervals: Vec<SimpleInterval>,
}

#[cfg(feature = "htsjdk-jni")]
impl<'a> GenomicsDBImport<'a> {
    fn onStartup<'j, S: crate::interval_argument_collection::IntervalString>(
        &self,
        env: &mut JNIEnv<'j>,
        args: &crate::interval_argument_collection::IntervalArgumentCollection<S>,
    ) -> HtsResult<ImportState<'a, 'j>> {
        let mode = initializeWorkspaceAndToolMode(
            env,
            self.workspace,
            self.incrementalImportWorkspace,
            self.intervalListOutputPathString,
            self.useGcsHdfsConnector,
        )
        .at(env, site("onStartup", 475))?;
        let input = HeaderInputs {
            variantPaths: self.variantPaths,
            sampleNameMapFile: self.sampleNameMapFile,
            headerOverride: self.headerOverride,
            bypassFeatureReader: self.bypassFeatureReader,
            avoidNio: self.avoidNio,
            cloudPrefetchBuffer: self.cloudPrefetchBuffer,
            cloudIndexPrefetchBuffer: self.cloudIndexPrefetchBuffer,
            addOutputVCFCommandLine: self.addOutputVCFCommandLine,
            command: self.command,
            getIntervalsFromExistingWorkspace: mode.getIntervalsFromExistingWorkspace,
            workspace: mode.workspace,
        };
        let at = |line| CallerScope::enter(&[site("onStartup", line)]);
        {
            let _scope = at(476);
            assertVariantPathsOrSampleNameFileWasSpecified(&input)?;
        }
        {
            let _scope = at(477);
            assertOverwriteWorkspaceAndIncrementalImportMutuallyExclusive(
                self.overwriteExistingWorkspace,
                mode.doIncrementalImport,
            )?;
        }
        {
            let _scope = at(478);
            assertAvoidNioConditionsAreValid(&input)?;
        }
        let headers = {
            let _scope = at(479);
            initializeHeaderAndSampleMappings(env, &input)
                .at_pending(env, site("onStartup", 479))?
        };
        // initializeHeaderAndSampleMappings rejects a missing dictionary.
        let intervals = {
            let _scope = at(480);
            initializeIntervals(
                env,
                &mode,
                args,
                &headers.mergedHeaderSequenceDictionary,
                self.mergeInputIntervals,
            )
            .at_pending(env, site("onStartup", 480))?
        };
        Ok(ImportState {
            mode,
            headers,
            intervals,
        })
    }

    fn traverse(
        &self,
        env: &mut JNIEnv,
        state: &ImportState,
        paths: &WorkspacePaths,
        service: Option<&crate::genomicsdb_import_config::InputPreloadExecutorService>,
    ) -> HtsResult<()> {
        let ImportState {
            mode,
            headers,
            intervals,
        } = state;
        let at = |line| site("traverse", line);
        if mode.getIntervalsFromExistingWorkspace {
            let fromVid;
            let output = if intervals.is_empty() {
                fromVid =
                    generateIntervalListFromVidMap(env, mode.workspace, &paths.vidMapJSONFile)
                        .at_pending(env, at(858))?;
                &fromVid
            } else {
                intervals
            };
            return writeIntervalListToFile(
                env,
                &headers.mergedHeaderSequenceDictionary,
                output,
                mode.intervalListOutputPathString
                    .expect("interval output mode requires an output path"),
            )
            .at_pending(env, at(860));
        }
        // In import mode the input checks require either -V or a sample map.
        let sampleNameMap = headers
            .sampleNameMap
            .as_ref()
            .expect("missing sample map after startup");
        let sampleCount = sampleNameMap.getNumSamples(env).at(env, at(866))?;
        let updatedBatchSize = if self.batchSize == 0 {
            sampleCount
        } else {
            self.batchSize
        };
        let importConfig = {
            let _scope = CallerScope::enter(&[at(868)]);
            let partitions = if intervals.is_empty() {
                generatePartitionListFromWorkspace(env, mode.workspace)
            } else {
                generatePartitionListFromIntervals(env, mode.workspace, intervals)
            }
            .at_pending(env, site("createImportConfig", 828))?;
            let input = crate::genomicsdb_import_config::ImportInputs {
                vcfBufferSizePerSample: self.vcfBufferSizePerSample,
                segmentSize: self.segmentSize,
                doConsolidation: self.doConsolidation,
                sharedPosixFSOptimizations: self.sharedPosixFSOptimizations,
                validateSampleToReaderMap: self.validateSampleToReaderMap,
                bypassFeatureReader: self.bypassFeatureReader,
                batchSize: self.batchSize,
                cloudPrefetchBuffer: self.cloudPrefetchBuffer,
                cloudIndexPrefetchBuffer: self.cloudIndexPrefetchBuffer,
                doIncrementalImport: mode.doIncrementalImport,
                inputPreloadExecutorService: service,
                callsetMapJSONFile: &paths.callsetMapJSONFile,
                vidMapJSONFile: &paths.vidMapJSONFile,
                vcfHeaderFile: &paths.vcfHeaderFile,
            };
            crate::genomicsdb_import_config::createImportConfig(
                env,
                &input,
                updatedBatchSize,
                &partitions,
                &headers.mergedHeaderLines,
                sampleNameMap,
            )
            .at_pending(env, at(868))?
        };
        // As in the Java tool, configuration is outside the importer's catch clauses.
        let mut executing = false;
        let result = (|| -> HtsResult<()> {
            let importer = env
                .new_object(
                    "org/genomicsdb/importer/GenomicsDBImporter",
                    "(Lorg/genomicsdb/model/ImportConfig;)V",
                    &[(&importConfig).into()],
                )
                .at(env, at(872))?;
            crate::gatk_genomicsdb_utils::updateImportProtobufVidMapping(env, &importer)
                .at_pending(env, at(874))?;
            if self.mergeContigsIntoNumPartitions != 0 {
                if !mode.doIncrementalImport {
                    {
                        let _scope = CallerScope::enter(&[at(877)]);
                        assertIntervalsCoverEntireContigs(env, &importer, intervals)
                            .at_pending(env, at(877))?;
                    }
                    env.call_method(
                        &importer,
                        "coalesceContigsIntoNumPartitions",
                        "(I)V",
                        &[self.mergeContigsIntoNumPartitions.into()],
                    )
                    .at(env, at(878))?;
                } else {
                    crate::logging_utils::log(env,LOGGER,"warn",concat!(
                        "genomicsdb-update-workspace-path was set, so ignoring ",
                        "merge-contigs-into-num-partitions. When updating workspaces, ",
                        "GenomicsDBImport must use the same partition boundaries/intervals as the original import"
                    ))?;
                }
            }
            executing = true;
            env.call_method(
                &importer,
                "executeImport",
                "(I)V",
                &[self.maxNumIntervalsToImportInParallel.into()],
            )?;
            Ok(())
        })();
        let Err(error) = result else {
            return Ok(());
        };
        // A failed future's cause was thrown on the executor. Handle it
        // before attaching traverse or the CLI frames to the importing thread.
        if let Some(completion) = exception_if(env, "java/util/concurrent/CompletionException")? {
            let cause = env
                .call_method(&completion, "getCause", "()Ljava/lang/Throwable;", &[])?
                .l()?;
            if !cause.is_null() && env.is_instance_of(&cause, "java/lang/RuntimeException")? {
                let user_message = env
                    .is_instance_of(&cause, "org/broadinstitute/hellbender/exceptions/UserException")?
                    .then(|| text(env, &cause, "getMessage"))
                    .transpose()?;
                env.throw(jni::objects::JThrowable::from(cause))?;
                let failure = crate::java_stack_trace::diagnostic(env, error, &[]);
                return Err(match user_message {
                    Some(message) => crate::reference_types::DetailedFailure(2, message, Some(failure.1)),
                    None => failure,
                });
            }
            // Non-runtime failures keep their CompletionException. Its
            // original stack also belongs to the executor thread.
            env.throw(jni::objects::JThrowable::from(completion))?;
            return Err(crate::java_stack_trace::diagnostic(env, error, &[]));
        }
        let error = if executing { at(886).propagates(env, error) } else { error };
        if let Some(cause) = exception_if(env, "java/io/IOException")? {
            return Err(caused(
                env,
                "Error initializing GenomicsDBImporter".into(),
                &cause,
                None,
                at(888),
            )?);
        }
        if let Some(cause) = exception_if(env, "java/lang/IllegalArgumentException")? {
            let message = env.new_string(format!(
                "Null feature reader found in sampleNameMap file: {}",
                self.sampleNameMapFile.unwrap_or("null")
            ))?;
            return Err(crate::java_stack_trace::wrap_native_cause(
                env,
                &cause,
                &message,
                crate::java_stack_trace::GATK_EXCEPTION,
                at(890),
            )?);
        }
        Err(error)
    }

    fn onTraversalSuccess(&self, env: &mut JNIEnv, mode: &WorkspaceMode) -> HtsResult<bool> {
        let message = if mode.getIntervalsFromExistingWorkspace {
            "Interval list generated!"
        } else if self.batchSize == 0 {
            "Import completed!"
        } else {
            "Import of all batches to GenomicsDB completed!"
        };
        crate::logging_utils::log(env, LOGGER, "info", message)?;
        Ok(true)
    }

    pub(crate) fn run_with_intervals<S: crate::interval_argument_collection::IntervalString>(
        &self,
        env: &mut JNIEnv,
        args: &crate::interval_argument_collection::IntervalArgumentCollection<S>,
    ) -> HtsResult<bool> {
        self.run_with_engine(env, args, false, |_, _| Ok(None))
    }

    /// A command-line invocation initializes GATKTool's optional inputs after
    /// the import header and intervals, and before modifying the workspace.
    pub(crate) fn run_with_engine<S: crate::interval_argument_collection::IntervalString>(
        &self,
        env: &mut JNIEnv,
        args: &crate::interval_argument_collection::IntervalArgumentCollection<S>,
        cli: bool,
        initialize: impl for<'j> FnOnce(
            &mut JNIEnv<'j>,
            &JObject<'j>,
        ) -> HtsResult<Option<crate::gatk_tool::GATKTool<'j>>>,
    ) -> HtsResult<bool> {
        use crate::genomicsdb_import_config::{initializeInputPreloadExecutorService, onShutdown};
        env.with_local_frame(128, |env| {
            let (state, engine) = importPhase(env, cli, None, |env| {
                let state = self.onStartup(env, args)?;
                let engine = initialize(env, &state.headers.mergedHeaderSequenceDictionary)?;
                Ok((state, engine))
            })?;
            let result = (|| {
                let (paths, executor) = importPhase(env, cli, Some(1124), |env| {
                    let paths = onTraversalStart(env, &state.mode, self.overwriteExistingWorkspace)?;
                    let executor = initializeInputPreloadExecutorService(
                        env,
                        self.vcfInitializerThreads,
                        &state.intervals,
                    )?;
                    Ok((paths, executor))
                })?;
                let result = importPhase(env, cli, Some(1126), |env| {
                    self.traverse(env, &state, &paths, executor.as_ref())
                }).and_then(|()| importPhase(env, cli, Some(1130), |env| {
                    self.onTraversalSuccess(env, &state.mode)
                }));
                onShutdown(env, executor.as_ref())?;
                result
            })();
            if let Some(engine) = engine {
                let result = result.map_err(|error| {
                    if env.exception_check().unwrap_or(false) {
                        crate::java_stack_trace::diagnostic(env, error, &[])
                    } else {
                        error
                    }
                });
                let closed = engine.close(env);
                let success = result?;
                closed?;
                return Ok(success);
            }
            result
        })
    }

    /// Run with standard interval merging and padding.
    pub fn run(&self, env: &mut JNIEnv, intervalStrings: Vec<String>) -> HtsResult<bool> {
        self.run_with_intervals(
            env,
            &crate::interval_argument_collection::IntervalArgumentCollection {
                intervalStrings,
                ..Default::default()
            },
        )
    }
}

// onStartup runs before doWork. Keep logical CLI frames scoped to the
// matching phase, including native user errors constructed inside that phase.
#[cfg(feature = "htsjdk-jni")]
fn importPhase<'j, T>(
    env: &mut JNIEnv<'j>,
    cli: bool,
    do_work_line: Option<i32>,
    body: impl FnOnce(&mut JNIEnv<'j>) -> HtsResult<T>,
) -> HtsResult<T> {
    if !cli {
        return body(env);
    }
    let mut frames = crate::gatk_tool::variantWalkerCallers(do_work_line.is_none());
    if let Some(line) = do_work_line {
        frames[0].line = line;
    } else {
        // GenomicsDBImport derives directly from GATKTool.
        frames.remove(0);
    }
    frames.reverse();
    let _scope = CallerScope::enter(&frames);
    body(env).map_err(|error| {
        if env.exception_check().unwrap_or(false) {
            crate::java_stack_trace::diagnostic(env, error, &CallerScope::frames())
        } else {
            error
        }
    })
}
