//! Traversal of typed feature sources with the release HTSJDK reader.
#![allow(non_snake_case)]
use crate::{
    feature_input::FeatureInput,
    feature_interval_iterator::{consume, queryNextInterval},
    index_utils::{createSequenceDictionaryFromFeatureIndex, isSequenceDictionaryFromIndex},
    interval_argument_collection::IntervalArgumentCollection,
    reference_types::{exists, hts_path, nio, pending, text, Failure, HtsResult},
    variant_walker::VariantWalker,
};
use jni::{objects::{JObject,GlobalRef}, JNIEnv};
use crate::simple_interval::SimpleInterval;

pub(crate) fn getSequenceDictionary<'a>(
    env: &mut JNIEnv<'a>,
    header: &JObject,
    path: &JObject,
    has_index: bool,
) -> HtsResult<JObject<'a>> {
    let dict = env
        .call_method(
            header,
            "getSequenceDictionary",
            "()Lhtsjdk/samtools/SAMSequenceDictionary;",
            &[],
        )?
        .l()?;
    if !dict.is_null() && !env.call_method(&dict, "isEmpty", "()Z", &[])?.z()? {
        return Ok(dict);
    }
    if has_index {
        return createSequenceDictionaryFromFeatureIndex(env, path);
    }
    Ok(JObject::null())
}

enum ReaderSite {
    Codec(i32),
    MissingReference,
    GenomicsDB(i32),
}

#[derive(Clone, Copy)]
pub(crate) enum ReaderOrigin<'a> {
    Driving,
    NamedFeature,
    Secondary,
    LocusFeature,
    MultiFeature,
    // FeatureInput caches the discovered codec class, never a codec instance.
    LocusDriving(&'a std::cell::OnceCell<GlobalRef>),
    LocusQuery(Option<&'a GlobalRef>),
    MultiQuery(&'a std::cell::OnceCell<GlobalRef>),
    MultiDriving(Option<&'a GlobalRef>, &'a str),
}

fn featureSourceCallers(site: ReaderSite, origin: ReaderOrigin) -> Vec<crate::java_stack_trace::Site> {
    use crate::java_stack_trace::Site;
    const SOURCE: &str = "org.broadinstitute.hellbender.engine.FeatureDataSource";
    let frame = |method, line| Site::new(SOURCE, method, "FeatureDataSource.java", line);
    let mut sites = match site {
        ReaderSite::Codec(line) => vec![frame("getCodecForFeatureInput", line), frame("getFeatureReader", 373)],
        ReaderSite::MissingReference => vec![frame("getFeatureReader", 361)],
        ReaderSite::GenomicsDB(line) => vec![frame("getGenomicsDBFeatureReader", line), frame("getFeatureReader", 365)],
    };
    sites.extend([frame("<init>", 319), frame("<init>", 291)]);
    if matches!(origin, ReaderOrigin::MultiQuery(_)) {
        sites.push(Site::new("org.broadinstitute.hellbender.engine.FeatureManager","addToFeatureSources","FeatureManager.java",225));
        sites.extend(crate::multi_variant_walker::drivingCallers(86));
        return sites;
    }
    let locus = matches!(origin, ReaderOrigin::LocusDriving(_) | ReaderOrigin::LocusQuery(_));
    const LOCUS: &str = "org.broadinstitute.hellbender.engine.VariantLocusWalker";
    if locus {
        let line = if matches!(origin, ReaderOrigin::LocusQuery(_)) {
            sites.push(Site::new("org.broadinstitute.hellbender.engine.FeatureManager", "addToFeatureSources", "FeatureManager.java", 245));
            80
        } else {
            // The constructor call follows getGenomicsDBOptions on line 76.
            76
        };
        sites.extend([
            Site::new(LOCUS, "initializeDrivingVariants", "VariantLocusWalker.java", line),
            Site::new("org.broadinstitute.hellbender.engine.VariantWalkerBase", "initializeFeatures", "VariantWalkerBase.java", 76),
        ]);
    } else if matches!(origin, ReaderOrigin::Driving) {
        sites.extend([
            Site::new("org.broadinstitute.hellbender.engine.VariantWalker", "initializeDrivingVariants", "VariantWalker.java", 58),
            Site::new("org.broadinstitute.hellbender.engine.VariantWalkerBase", "initializeFeatures", "VariantWalkerBase.java", 76),
        ]);
    } else {
        const MANAGER: &str = "org.broadinstitute.hellbender.engine.FeatureManager";
        sites.extend([
            Site::new(MANAGER, "addToFeatureSources", "FeatureManager.java", 245),
            Site::new(MANAGER, "initializeFeatureSources", "FeatureManager.java", 208),
            Site::new(MANAGER, "<init>", "FeatureManager.java", 155),
            if matches!(origin, ReaderOrigin::LocusFeature | ReaderOrigin::NamedFeature) {
                Site::new("org.broadinstitute.hellbender.engine.GATKTool", "initializeFeatures", "GATKTool.java", 513)
            } else {
                Site::new("org.broadinstitute.hellbender.engine.VariantWalkerBase", "initializeFeatures", "VariantWalkerBase.java", 75)
            },
        ]);
    }
    sites.push(Site::new("org.broadinstitute.hellbender.engine.GATKTool", "onStartup", "GATKTool.java", 742));
    if matches!(origin, ReaderOrigin::LocusFeature | ReaderOrigin::NamedFeature) {
        sites.extend(crate::java_stack_trace::CallerScope::frames());
        return sites;
    }
    let mut callers = crate::gatk_tool::variantWalkerCallers(true);
    if locus {
        callers[0] = Site::new(LOCUS, "onStartup", "VariantLocusWalker.java", 63);
    } else if matches!(origin, ReaderOrigin::MultiFeature) {
        callers[0] = crate::multi_variant_walker::STARTUP;
    }
    sites.extend(callers);
    sites
}

fn openTypedFeatureReader<'a>(
    env: &mut JNIEnv<'a>,
    path: &JObject,
    feature: FeatureInput,
    absolute: &JObject,
    origin: ReaderOrigin,
    cached: Option<&GlobalRef>,
) -> HtsResult<JObject<'a>> {
    let codec = if let Some(cached) = cached {
        let class: &jni::objects::JClass = cached.as_obj().into();
        let codec = env.new_object(class, "()V", &[])?;
        let uri = env.call_method(absolute, "toUri", "()Ljava/net/URI;", &[])?.l()?;
        let location = env.call_method(uri, "toString", "()Ljava/lang/String;", &[])?.l()?;
        if !env.call_method(&codec, "canDecode", "(Ljava/lang/String;)Z", &[(&location).into()])?.z()? {
            let name = text(env, cached.as_obj(), "getSimpleName")?;
            let path = text(env, path, "toString")?;
            return Err(Failure(3, format!("org.broadinstitute.hellbender.exceptions.GATKException: {name} cannot decode {path}")));
        }
        codec
    } else if matches!(origin, ReaderOrigin::NamedFeature) {
        let codec = crate::feature_manager::getNamedFeatureCodec(env, path)?;
        feature.setFeatureCodecClass(env, &codec)?;
        codec
    } else {
        let codec = crate::feature_manager::getVariantCodec(env, path).map_err(|error| {
            if matches!(origin, ReaderOrigin::Driving | ReaderOrigin::LocusDriving(_) | ReaderOrigin::MultiQuery(_)) && error.0 == 3 {
                error.at_runtime(&featureSourceCallers(ReaderSite::Codec(397), origin))
            } else {
                error
            }
        })?;
        if let ReaderOrigin::LocusDriving(cache) | ReaderOrigin::MultiQuery(cache) = origin {
            let class = env.get_object_class(&codec)?;
            let _ = cache.set(env.new_global_ref(class)?);
        }
        codec
    };
    if let ReaderOrigin::MultiDriving(_, name) = origin {
        if env.is_instance_of(&codec, "htsjdk/tribble/NameAwareCodec")? {
            let name = env.new_string(name)?;
            env.call_method(&codec, "setName", "(Ljava/lang/String;)V", &[(&name).into()])?;
        }
    }
    let location = env.new_string(feature.getFeaturePath())?;
    Ok(env.call_static_method("htsjdk/tribble/AbstractFeatureReader","getFeatureReader",
        "(Ljava/lang/String;Lhtsjdk/tribble/FeatureCodec;Z)Lhtsjdk/tribble/AbstractFeatureReader;",
        &[(&location).into(),(&codec).into(),false.into()])?.l()?)
}
/// Whole-file traversal, without applying the driving tool's -L or requiring
/// a query index on an uncompressed input. Close the iterator before the reader.
pub(crate) fn forEachNamedFeature(
    env: &mut JNIEnv,
    input: FeatureInput,
    mut accept: impl FnMut(&mut JNIEnv, &JObject) -> HtsResult<()>,
) -> HtsResult<()> {
    use crate::java_stack_trace::{with_close, Site};
    const OWNER: &str = "org.broadinstitute.hellbender.engine.FeatureDataSource";
    let close = Site::new(OWNER, "close", "FeatureDataSource.java", 660);
    let close_iter = Site::new(OWNER, "closeOpenIterationIfNecessary", "FeatureDataSource.java", 672);
    env.with_local_frame(96, |env| {
        let source = getFeatureReader(env, input, ReaderOrigin::NamedFeature, None)?;
        with_close(env, &source.reader, (close, close), |env| {
            let iter = env.call_method(
                &source.reader, "iterator", "()Lhtsjdk/tribble/CloseableTribbleIterator;", &[],
            )?.l()?;
            let result = with_close(env, &iter, (close_iter, close_iter), |env| {
                while env.call_method(&iter, "hasNext", "()Z", &[])?.z()? {
                    env.with_local_frame(16, |env| -> HtsResult<()> {
                        let feature = env.call_method(&iter, "next", "()Ljava/lang/Object;", &[])?.l()?;
                        accept(env, &feature)
                    })?;
                }
                Ok(())
            });
            if !env.exception_check()? {
                let logged = logCacheOnClose(env, input, Default::default());
                return result.and(logged);
            }
            result
        })
    })
}

pub(crate) fn iterator(
    env: &mut JNIEnv,
    input: FeatureInput,
    args: &IntervalArgumentCollection,
    walker: &mut impl VariantWalker,
) -> HtsResult<()> {
    iterator_with_reference(env, input, args, walker, &JObject::null(), false)
}

pub(crate) fn iterator_with_reference(
    env: &mut JNIEnv,
    input: FeatureInput,
    args: &IntervalArgumentCollection,
    walker: &mut impl VariantWalker,
    reference_dict: &JObject,
    disable_dictionary_validation: bool,
) -> HtsResult<()> {
    let feature = input.withName(env, crate::variant_walker::DRIVING_VARIANT_FILE)?;
    let FeatureReaderInput {
        reader,
        path,
        hasIndex: has_index,
        supportsRandomAccess,
    } = getFeatureReader(
        env,
        feature,
        ReaderOrigin::Driving,
        walker.genomicsDBOptions(),
    )?;
    let result = (|| {
        let header = env.call_method(&reader, "getHeader", "()Ljava/lang/Object;", &[])?.l()?;
        let secondary_sources = walker.secondaryDictionaries();
        let secondary = secondary_sources.first();
        let master=walker.masterDictionary();
        let reads=walker.readDictionary();
        let read_dict=reads.as_ref().map(|(d,_)|d.as_obj());
        let cram=reads.as_ref().is_some_and(|(_,cram)|*cram);
        if secondary.is_some() || master.is_some() || reads.is_some() || walker.needsTraversalDictionary() || args.intervalsSpecified() || (!reference_dict.is_null() && !disable_dictionary_validation) {
            let feature_dict = getSequenceDictionary(env, &header, &path, has_index)?;
            let fallback=master.as_ref().map(|m|m.as_obj()).or_else(||(!reference_dict.is_null()).then_some(reference_dict)).or(read_dict).unwrap_or(reference_dict);
            let default_dict = if !fallback.is_null() && (feature_dict.is_null() || isSequenceDictionaryFromIndex(env, &feature_dict)?) {
                fallback
            } else if feature_dict.is_null() {
                secondary.as_ref().map_or(&feature_dict,|d|d.as_obj())
            } else {
                &feature_dict
            };
            let interval_dictionary=if args.intervalsSpecified(){walker.bestAvailableDictionary(env,true)?}else{None};
            let dict=interval_dictionary.as_ref().map_or(default_dict,|d|d.as_obj());
            walker.setTraversalDictionary(env, dict)?;
            let intervals = if args.intervalsSpecified() {
              if dict.is_null() {
                return Err(Failure(2, concat!(
                    "We require a sequence dictionary from a reference, a source of reads, or a source of variants to process intervals.  ",
                    "Since reference and reads files generally contain sequence dictionaries, this error most commonly occurs ",
                    "for VariantWalkers that do not require a reference or reads.  You can fix the problem by passing a reference file with a sequence dictionary ",
                    "via the -R argument or you can run the tool UpdateVCFSequenceDictionary on your vcf."
                ).into()));
            }
            &args.getTraversalParameters(env, dict)?.0[..]
            } else {
                &[]
            };
            if !disable_dictionary_validation {
                // GATKTool.validateSequenceDictionaries preserves source precedence and CRAM superset requirements.
                let reference=(!reference_dict.is_null()).then_some(reference_dict);
                let driving=(!feature_dict.is_null()).then_some(&feature_dict);
                let features=secondary_sources.iter().map(|s|s.as_obj()).chain(driving);
                if let Some(master)=&master {
                    for (label,other,superset) in [("reads",read_dict,cram),("reference",reference,cram)].into_iter().chain(features.clone().map(|f|("features",Some(f),false))) {
                        if let Some(other)=other {
                            crate::gatk_tool::validateDictionaryObjects(env,"master sequence dictionary",master.as_obj(),label,other,superset)?;
                        }
                    }
                }
                if let (Some(reference),Some(reads))=(reference, read_dict) {
                    crate::gatk_tool::validateDictionaryObjects(env,"reference",reference,"reads",reads,cram)?;
                }
                let validation_dictionary=walker.bestAvailableDictionary(env,false)?;
                let best=validation_dictionary.as_ref().map_or(default_dict,|d|d.as_obj());
                for feature in features {
                    for (label,other) in [("reference",reference),("reads",read_dict),("best available",(!best.is_null()).then_some(best))]{
                        if let Some(other)=other {
                            if !env.is_same_object(other,feature)? {
                                crate::gatk_tool::validateDictionaryObjects(env,label,other,"features",feature,false)?;
                            }
                        }
                    }
                }
            }
            if !intervals.is_empty() {
                if !supportsRandomAccess {
                    let pathname = feature.getFeaturePath();
                    return Err(Failure(2, format!("Input {pathname} must support random access to enable traversal by intervals. If it's a file, please index it using the bundled tool IndexFeatureFile")));
                }
                walker.onTraversalStart(env, &header)?;
                return walker.traverse(env, |env, walker, pipeline| {
                    queryNextInterval(env, &reader, dict, intervals, walker, pipeline)
                });
            }
        }
        walker.onTraversalStart(env, &header)?;
        let methods = crate::feature_interval_iterator::IteratorMethods::new(env)?;
        walker.traverse(env, |env, walker, pipeline| {
            let it = env.call_method(&reader, "iterator", "()Lhtsjdk/tribble/CloseableTribbleIterator;", &[])?.l()?;
            consume(env, &it, None, walker, pipeline, &methods)
        })
    })().map_err(|e| pending(env, e));
    let closed = env
        .call_method(&reader, "close", "()V", &[])
        .map(|_| ())
        .map_err(|e| pending(env, e.into()));
    result.and(closed)
}

pub(crate) use crate::genomicsdb_options::GenomicsDBOptions;
pub(crate) struct FeatureReaderInput<'j> {
    pub(crate) reader: JObject<'j>,
    pub(crate) path: JObject<'j>,
    pub(crate) hasIndex: bool,
    pub(crate) supportsRandomAccess: bool,
}
pub(crate) fn getFeatureReader<'j>(
    env: &mut JNIEnv<'j>,
    feature: FeatureInput,
    origin: ReaderOrigin,
    genomics: Option<GenomicsDBOptions>,
) -> HtsResult<FeatureReaderInput<'j>> {
    let input = feature.getFeaturePath();
    let source = if let (Some(options), Some(ws)) =
        (genomics, crate::io_utils::getGenomicsDBPath(input))
    {
        let (reader, path) = getGenomicsDBFeatureReader(env, ws, feature, options, origin)?;
        FeatureReaderInput {
            reader,
            path,
            hasIndex: false,
            supportsRandomAccess: true,
        }
    } else {
        let hts = hts_path(env, input)?;
        let path = nio(env, &hts)?;
        let absolute = env
            .call_method(&path, "toAbsolutePath", "()Ljava/nio/file/Path;", &[])?
            .l()?;
        let cached = match origin {
            ReaderOrigin::LocusQuery(class) | ReaderOrigin::MultiDriving(class, _) => class,
            ReaderOrigin::NamedFeature => feature.getFeatureCodecClass(),
            _ => None,
        };
        if cached.is_none() && !exists(env, &path)? {
            let uri = env
                .call_method(&absolute, "toUri", "()Ljava/net/URI;", &[])?
                .l()?;
            let error = Failure(2, format!("Couldn't read file {}. Error was: It doesn't exist.", text(env, &uri, "toString")?));
            use crate::java_stack_trace::Site;
            let mut sites = vec![Site::new("org.broadinstitute.hellbender.utils.io.IOUtils", "assertFileIsReadable", "IOUtils.java", 839)];
            sites.extend(featureSourceCallers(ReaderSite::Codec(396), origin));
            return Err(error.with_java_trace("org.broadinstitute.hellbender.exceptions.UserException$CouldNotReadInputFile", &sites));
        }
        let reader = openTypedFeatureReader(env, &path, feature, &absolute, origin, cached)?;
        let hasIndex = env.call_method(&reader, "isQueryable", "()Z", &[])?.z()?;
        FeatureReaderInput {
            reader,
            path,
            hasIndex,
            supportsRandomAccess: hasIndex,
        }
    };
    // FeatureDataSource's block-compressed suffix restriction also applies to GenomicsDB.
    if !source.hasIndex {
        let raw = env.new_string(input)?;
        let blocked = env
            .call_static_method(
                "htsjdk/samtools/util/IOUtil",
                "hasBlockCompressedExtension",
                "(Ljava/lang/String;)Z",
                &[(&raw).into()],
            )?
            .z()?;
        if blocked {
            env.call_method(&source.reader, "close", "()V", &[])?;
            let name = feature.toString(env)?;
            return Err(Failure(2,format!("An index is required but was not found for file {name}. Support for unindexed block-compressed files has been temporarily disabled. Try running IndexFeatureFile on the input.")));
        }
    }
    Ok(source)
}

/// FeatureDataSource.getGenomicsDBFeatureReader. GenomicsDB has a query interface and no Tribble index.
#[allow(non_snake_case)]
pub(crate) fn getGenomicsDBFeatureReader<'j>(
    env: &mut JNIEnv<'j>,
    ws: &str,
    feature: FeatureInput,
    db_options: GenomicsDBOptions,
    origin: ReaderOrigin,
) -> HtsResult<(JObject<'j>, JObject<'j>)> {
    let rf = db_options.reference.ok_or_else(|| {
        Failure(
            2,
            "You must provide a reference if you want to load from GenomicsDB".into(),
        ).with_java_trace(
            "org.broadinstitute.hellbender.exceptions.UserException$MissingReference",
            &featureSourceCallers(ReaderSite::MissingReference, origin),
        )
    })?;
    let reference = crate::io_utils::getPath(env, rf)?;
    let absolute = env
        .call_method(&reference, "toAbsolutePath", "()Ljava/nio/file/Path;", &[])?
        .l()?;
    let path = crate::io_utils::getPath(env, ws)?;
    let absolute_ws = env
        .call_method(&path, "toAbsolutePath", "()Ljava/nio/file/Path;", &[])?
        .l()?;
    let workspace = if ws.contains("://") {
        ws.to_owned()
    } else {
        text(env, &absolute_ws, "toString")?
    };
    let options = env.new_object_array(0, "java/nio/file/LinkOption", JObject::null())?;
    if env
        .call_static_method(
            "java/nio/file/Files",
            "notExists",
            "(Ljava/nio/file/Path;[Ljava/nio/file/LinkOption;)Z",
            &[(&path).into(), (&options).into()],
        )?
        .z()?
    {
        let name = feature.toString(env)?;
        return Err(Failure(
            2,
            format!("GenomicsDB workspace {name} does not exist"),
        ).with_java_trace(
            "org.broadinstitute.hellbender.exceptions.UserException",
            &featureSourceCallers(ReaderSite::GenomicsDB(445), origin),
        ));
    }
    use crate::{genomicsdb_constants as names, io_utils};
    let callset = io_utils::appendPathToDir(env, &workspace, names::DEFAULT_CALLSETMAP_FILE_NAME)?;
    let vidmap = io_utils::appendPathToDir(env, &workspace, names::DEFAULT_VIDMAP_FILE_NAME)?;
    let header = io_utils::appendPathToDir(env, &workspace, names::DEFAULT_VCFHEADER_FILE_NAME)?;
    {
        let mut frames = featureSourceCallers(ReaderSite::GenomicsDB(452), origin);
        frames.reverse();
        let _scope = crate::java_stack_trace::CallerScope::enter(&frames);
        io_utils::assertPathsAreReadable(env, &[&callset, &vidmap, &header])?;
    }
    let reference = text(env, &absolute, "toString")?;
    let cfg = crate::gatk_genomicsdb_utils::createExportConfiguration(
        env, &workspace, &reference, &callset, &vidmap, &header, db_options,
    )?;
    let codec = if db_options.args.useBCFCodec {
        env.new_object("htsjdk/variant/bcf2/BCF2Codec", "()V", &[])?
    } else {
        env.new_object("htsjdk/variant/vcf/VCFCodec", "()V", &[])?
    };
    let none = env
        .call_static_method("java/util/Optional", "empty", "()Ljava/util/Optional;", &[])?
        .l()?;
    let reader=match env.new_object("org/genomicsdb/reader/GenomicsDBFeatureReader","(Lorg/genomicsdb/model/GenomicsDBExportConfiguration$ExportConfiguration;Lhtsjdk/tribble/FeatureCodec;Ljava/util/Optional;)V",&[(&cfg).into(),(&codec).into(),(&none).into()]) {
        Ok(r)=>r,
        Err(e)=>{
            if crate::reference_types::exception_if(env,"java/io/IOException")?.is_some() {
                return Err(Failure(2,"Couldn't create GenomicsDBFeatureReader".into()));
            }
            return Err(e.into());
        }
    };
    Ok((reader, path))
}

/// FeatureDataSource(String) searches all codecs. Its logical name is the
/// supplied string, including when that string is itself an absolute path.
pub(crate) enum FeatureHeader<'j> {
    Java(JObject<'j>),
    Native(Option<&'static str>),
}
pub(crate) fn readFeatureHeader<'j>(
    env: &mut JNIEnv<'j>,
    input: &str,
) -> HtsResult<FeatureHeader<'j>> {
    if crate::io_utils::getGenomicsDBPath(input).is_some() {
        // This constructor supplies GenomicsDBOptions with a null reference.
        return Err(Failure(
            2,
            "You must provide a reference if you want to load from GenomicsDB".into(),
        ));
    }
    let path_spec = crate::gatk_path::parse(env, "variant", input, None)?;
    let path = crate::gatk_path::toPath(env, &path_spec)?;
    let absolute = env
        .call_method(&path, "toAbsolutePath", "()Ljava/nio/file/Path;", &[])?
        .l()?;
    let uri = env
        .call_method(&absolute, "toUri", "()Ljava/net/URI;", &[])?
        .l()?;
    let options = env.new_object_array(0, "java/nio/file/LinkOption", JObject::null())?;
    let issue = if !exists(env, &path)? {
        Some("It doesn't exist.")
    } else if !env
        .call_static_method(
            "java/nio/file/Files",
            "isRegularFile",
            "(Ljava/nio/file/Path;[Ljava/nio/file/LinkOption;)Z",
            &[(&path).into(), (&options).into()],
        )?
        .z()?
    {
        Some("It isn't a regular file")
    } else if !env
        .call_static_method(
            "java/nio/file/Files",
            "isReadable",
            "(Ljava/nio/file/Path;)Z",
            &[(&path).into()],
        )?
        .z()?
    {
        Some("It is not readable, check the file permissions")
    } else {
        None
    };
    if let Some(issue) = issue {
        return Err(Failure(
            2,
            format!(
                "Couldn't read file {}. Error was: {issue}",
                text(env, &uri, "toString")?
            ),
        ));
    }
    let raw = env.new_string(input)?;
    let compressed = env
        .call_static_method(
            "htsjdk/samtools/util/IOUtil",
            "hasBlockCompressedExtension",
            "(Ljava/lang/String;)Z",
            &[(&raw).into()],
        )?
        .z()?;
    let codec = crate::feature_manager::getCodecForFile(env, &path)?;
    let (header, hasIndex) = match codec {
        crate::feature_manager::Codec::Hts(codec) => {
            let id = env
                .call_static_method(
                    "java/util/function/Function",
                    "identity",
                    "()Ljava/util/function/Function;",
                    &[],
                )?
                .l()?;
            let reader=env.call_static_method("htsjdk/tribble/AbstractFeatureReader","getFeatureReader","(Ljava/lang/String;Ljava/lang/String;Lhtsjdk/tribble/FeatureCodec;ZLjava/util/function/Function;Ljava/util/function/Function;)Lhtsjdk/tribble/AbstractFeatureReader;",&[(&raw).into(),(&JObject::null()).into(),(&codec).into(),false.into(),(&id).into(),(&id).into()])?.l()?;
            let result = (|| -> HtsResult<_> {
                let indexed = env.call_method(&reader, "hasIndex", "()Z", &[])?.z()?;
                let header = env
                    .call_method(&reader, "getHeader", "()Ljava/lang/Object;", &[])?
                    .l()?;
                Ok((FeatureHeader::Java(header), indexed))
            })();
            let close = env.call_method(&reader, "close", "()V", &[]);
            let val = result?;
            close?;
            val
        }
        crate::feature_manager::Codec::Gatk(codec) => {
            let class = crate::index_lines::readHeaderClass(env, &path, input, codec, compressed)?;
            let indexed = if compressed {
                let uri = text(env, &uri, "toString")?;
                let index = crate::io_utils::getPath(env, &format!("{uri}.tbi"))?;
                exists(env, &index)?
            } else {
                false
            };
            (FeatureHeader::Native(class), indexed)
        }
    };
    if compressed && !hasIndex {
        let name = FeatureInput::named(input, input).toString(env)?;
        return Err(Failure(2,format!("An index is required but was not found for file {name}. Support for unindexed block-compressed files has been temporarily disabled. Try running IndexFeatureFile on the input.")));
    }
    Ok(header)
}

pub(crate) const DEFAULT_QUERY_LOOKAHEAD_BASES: i32 = 1000;

pub(crate) struct IndexedFeatureSource {
    pub(crate) reader: GlobalRef,
    path: String,
    pub(crate) queryable: bool,
    lookahead: i32,
    pub(crate) dict: Option<GlobalRef>,
    pub(crate) cache: crate::feature_cache::FeatureCache,
}
impl IndexedFeatureSource {
    pub(crate) fn open(
        env: &mut JNIEnv,
        feature: FeatureInput,
        reference: Option<&str>,
    ) -> HtsResult<Self> {
        Self::openWithOptions(env, feature, GenomicsDBOptions { reference, ..Default::default() })
    }
    pub(crate) fn openWithOptions(
        env: &mut JNIEnv,
        feature: FeatureInput,
        options: GenomicsDBOptions,
    ) -> HtsResult<Self> {
        Self::openFrom(env, feature, options, ReaderOrigin::Secondary)
    }
    pub(crate) fn openFrom(
        env: &mut JNIEnv,
        feature: FeatureInput,
        options: GenomicsDBOptions,
        origin: ReaderOrigin,
    ) -> HtsResult<Self> {
        let FeatureReaderInput {
            reader,
            path,
            hasIndex: has_index,
            supportsRandomAccess: queryable,
        } = getFeatureReader(env, feature, origin, Some(options))?;
        let result = (|| -> HtsResult<Self> {
            let header = env
                .call_method(&reader, "getHeader", "()Ljava/lang/Object;", &[])?
                .l()?;
            // Only VCF and SVFeaturesHeader supply a dictionary to GATK.
            // NamedFeature codecs (BED and interval_list) use the index only.
            let dict = if matches!(origin, ReaderOrigin::NamedFeature) {
                if has_index {
                    createSequenceDictionaryFromFeatureIndex(env, &path)?
                } else {
                    JObject::null()
                }
            } else {
                getSequenceDictionary(env, &header, &path, has_index)?
            };
            let dict = if dict.is_null() {
                None
            } else {
                Some(env.new_global_ref(&dict)?)
            };
            Ok(Self {
                reader: env.new_global_ref(&reader)?,
                path: feature.getFeaturePath().to_owned(),
                queryable,
                lookahead: if matches!(origin, ReaderOrigin::LocusQuery(_)) {
                    0
                } else if matches!(origin, ReaderOrigin::LocusFeature | ReaderOrigin::NamedFeature) {
                    DEFAULT_QUERY_LOOKAHEAD_BASES
                } else {
                    crate::variant_walker_base::VariantWalkerBase::DEFAULT_DRIVING_VARIANTS_LOOKAHEAD_BASES
                },
                dict,
                cache: Default::default(),
            })
        })().map_err(|e| pending(env, e));
        if result.is_err() {
            // Preserve the header/dictionary error if closing the reader also fails.
            let _ = env.call_method(&reader, "close", "()V", &[])
                .map_err(|e| pending(env, e.into()));
        }
        result
    }
    // FeatureDataSource.queryAndPrefetch and refillQueryCache.
    pub(crate) fn queryAndPrefetch(
        &mut self,
        env: &mut JNIEnv,
        loc: &SimpleInterval,
    ) -> HtsResult<()> {
        if !self.queryable {
            return Err(Failure(2,format!("Input {} must support random access to enable queries by interval. If it's a file, please index it using the bundled tool IndexFeatureFile",self.path)));
        }
        if self.cache.cacheHit(loc) {
            self.cache.trimToNewStartPosition(loc.getStart());
            return Ok(());
        }
        // VariantWalkerBase.initializeFeatures uses its own lookahead for side inputs.
        let end = loc
            .getEnd()
            .checked_add(self.lookahead)
            .ok_or_else(|| Failure(3, "java.lang.ArithmeticException: integer overflow".into()))?;
        let interval = SimpleInterval::new(Some(loc.getContig()), loc.getStart(), end)
            .map_err(|e| Failure(3, e.to_string()))?;
        let contig = env.new_string(loc.getContig())?;
        let it = env
            .call_method(
                self.reader.as_obj(),
                "query",
                "(Ljava/lang/String;II)Lhtsjdk/tribble/CloseableTribbleIterator;",
                &[(&contig).into(), loc.getStart().into(), end.into()],
            )?
            .l()?;
        let filled = self
            .cache
            .fill(env, &it, interval)
            .map_err(|e| pending(env, e));
        let closed = env
            .call_method(&it, "close", "()V", &[])
            .map(|_| ())
            .map_err(|e| pending(env, e.into()));
        filled.and(closed)
    }
}

/// FeatureDataSource.close reports the feature name separately from the cache query totals.
pub(crate) fn logCacheOnClose(
    env: &mut JNIEnv,
    input: FeatureInput,
    statistics: crate::feature_cache::CacheStatistics,
) -> HtsResult<()> {
    env.with_local_frame(24, |env| {
        let name = input.toString(env)?;
        crate::logging_utils::log(
            env, "org.broadinstitute.hellbender.engine.FeatureDataSource", "debug",
            &format!("Cache statistics for FeatureInput {name}:"),
        )?;
        statistics.printCacheStatistics(env, "")
    })
}

/// A non-driving VCF FeatureInput. GenomicsDBImport reads the merge header
/// before GATKTool opens the actual feature source, even if dictionary
/// validation is disabled. Retain the reader until onShutdown.
pub(crate) struct HeaderFeature<'a> {
    feature: FeatureInput<'a>,
    path: &'a JObject<'a>,
    reader: Option<GlobalRef>,
}

impl<'a> HeaderFeature<'a> {
    pub(crate) fn new(feature: FeatureInput<'a>, path: &'a JObject<'a>) -> Self {
        Self { feature, path, reader: None }
    }

    pub(crate) fn open<'j>(
        &mut self, env: &mut JNIEnv<'j>, cloud: i32, index: i32, validate: bool,
    ) -> HtsResult<Option<JObject<'j>>> {
        let data = crate::bucket_utils::getPrefetchingWrapper(env, self.path, cloud)?;
        let indices = crate::bucket_utils::getPrefetchingWrapper(env, self.path, index)?;
        let codec = crate::feature_manager::getVariantCodec(env, self.path)?;
        let raw = env.new_string(self.feature.getFeaturePath())?;
        let reader = env.call_static_method(
            "htsjdk/tribble/AbstractFeatureReader", "getFeatureReader",
            "(Ljava/lang/String;Ljava/lang/String;Lhtsjdk/tribble/FeatureCodec;ZLjava/util/function/Function;Ljava/util/function/Function;)Lhtsjdk/tribble/AbstractFeatureReader;",
            &[(&raw).into(), (&JObject::null()).into(), (&codec).into(), false.into(),
                (&data).into(), (&indices).into()],
        )?.l()?;
        self.reader = Some(env.new_global_ref(&reader)?);
        let has_index = env.call_method(&reader, "hasIndex", "()Z", &[])?.z()?;
        if !has_index && env.call_static_method(
            "htsjdk/samtools/util/IOUtil", "hasBlockCompressedExtension",
            "(Ljava/lang/String;)Z", &[(&raw).into()],
        )?.z()? {
            use crate::java_stack_trace::{CallerScope, Site};
            let name = self.feature.toString(env)?;
            let source = "org.broadinstitute.hellbender.engine.FeatureDataSource";
            let manager = "org.broadinstitute.hellbender.engine.FeatureManager";
            let tool = "org.broadinstitute.hellbender.engine.GATKTool";
            let mut sites = vec![
                Site::new(source, "<init>", "FeatureDataSource.java", 339),
                Site::new(source, "<init>", "FeatureDataSource.java", 291),
                Site::new(manager, "addToFeatureSources", "FeatureManager.java", 245),
                Site::new(manager, "initializeFeatureSources", "FeatureManager.java", 208),
                Site::new(manager, "<init>", "FeatureManager.java", 155),
                Site::new(tool, "initializeFeatures", "GATKTool.java", 513),
                Site::new(tool, "onStartup", "GATKTool.java", 742),
            ];
            sites.extend(CallerScope::frames());
            return Err(Failure(2, format!("An index is required but was not found for file {name}. Support for unindexed block-compressed files has been temporarily disabled. Try running IndexFeatureFile on the input."))
                .with_java_trace("org.broadinstitute.hellbender.exceptions.UserException$MissingIndex", &sites));
        }
        if !validate {
            return Ok(None);
        }
        let header = env.call_method(&reader, "getHeader", "()Ljava/lang/Object;", &[])?.l()?;
        let dictionary = getSequenceDictionary(env, &header, self.path, has_index)?;
        Ok((!dictionary.is_null()).then_some(dictionary))
    }

    pub(crate) fn close(&mut self, env: &mut JNIEnv) -> HtsResult<()> {
        if let Some(reader) = self.reader.take() {
            let logged = logCacheOnClose(env, self.feature, Default::default());
            env.call_method(reader.as_obj(), "close", "()V", &[])?;
            logged?;
        }
        Ok(())
    }
}
