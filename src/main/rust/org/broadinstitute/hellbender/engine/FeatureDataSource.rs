//! Traversal of a local VCF or BCF feature source with the release HTSJDK reader.
#![allow(non_snake_case)]
use crate::{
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

pub(crate) fn openVariantFeatureReader<'a>(
    env: &mut JNIEnv<'a>,
    path: &JObject,
    raw: &str,
) -> HtsResult<JObject<'a>> {
    let codec = crate::feature_manager::getVariantCodec(env, path)?;
    let location = env.new_string(raw)?;
    Ok(env.call_static_method("htsjdk/tribble/AbstractFeatureReader","getFeatureReader",
        "(Ljava/lang/String;Lhtsjdk/tribble/FeatureCodec;Z)Lhtsjdk/tribble/AbstractFeatureReader;",
        &[(&location).into(),(&codec).into(),false.into()])?.l()?)
}
pub(crate) fn iterator(
    env: &mut JNIEnv,
    input: &str,
    args: &IntervalArgumentCollection,
    walker: &mut impl VariantWalker,
) -> HtsResult<()> {
    iterator_with_reference(env, input, args, walker, &JObject::null(), false)
}

pub(crate) fn iterator_with_reference(
    env: &mut JNIEnv,
    input: &str,
    args: &IntervalArgumentCollection,
    walker: &mut impl VariantWalker,
    reference_dict: &JObject,
    disable_dictionary_validation: bool,
) -> HtsResult<()> {
    let typed = walker.useFeatureCodec();
    let FeatureReaderInput {
        reader,
        path,
        pathname,
        hasIndex: has_index,
        supportsRandomAccess,
    } = getFeatureReader(
        env,
        input,
        Some("drivingVariantFile"),
        typed,
        walker.genomicsDBOptions(),
    )?;
    let result = (|| {
        let header=if typed {env.call_method(&reader,"getHeader","()Ljava/lang/Object;",&[])?}else{env.call_method(&reader,"getFileHeader","()Lhtsjdk/variant/vcf/VCFHeader;",&[])?}.l()?;
        let secondary_sources=walker.secondaryDictionaries();
        let secondary=secondary_sources.first();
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
                    return Err(Failure(2, format!("Input {pathname} must support random access to enable traversal by intervals. If it's a file, please index it using the bundled tool IndexFeatureFile")));
                }
                walker.onTraversalStart(env, &header)?;
                return walker.traverse(env, |env, walker, pipeline| {
                    queryNextInterval(env, &reader, dict, intervals, walker, pipeline)
                });
            }
        }
        walker.onTraversalStart(env, &header)?;
        walker.traverse(env, |env, walker, pipeline| {
            let it = env.call_method(&reader, "iterator", if typed {"()Lhtsjdk/tribble/CloseableTribbleIterator;"} else {"()Lhtsjdk/samtools/util/CloseableIterator;"}, &[])?.l()?;
            consume(env, &it, None, walker, pipeline)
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
    pub(crate) pathname: String,
    pub(crate) hasIndex: bool,
    pub(crate) supportsRandomAccess: bool,
}
pub(crate) fn getFeatureReader<'j>(
    env: &mut JNIEnv<'j>,
    input: &str,
    tag: Option<&str>,
    typed: bool,
    genomics: Option<GenomicsDBOptions>,
) -> HtsResult<FeatureReaderInput<'j>> {
    let source = if let (Some(options), Some(ws)) =
        (genomics, crate::io_utils::getGenomicsDBPath(input))
    {
        let (reader, path, pathname) = getGenomicsDBFeatureReader(env, ws, tag, options.reference)?;
        FeatureReaderInput {
            reader,
            path,
            pathname: absoluteGenomicsDBURI(&pathname),
            hasIndex: false,
            supportsRandomAccess: true,
        }
    } else {
        let hts = hts_path(env, input)?;
        let path = nio(env, &hts)?;
        let absolute = env
            .call_method(&path, "toAbsolutePath", "()Ljava/nio/file/Path;", &[])?
            .l()?;
        let pathname = text(env, &absolute, "toString")?;
        if !exists(env, &path)? {
            let uri = env
                .call_method(&absolute, "toUri", "()Ljava/net/URI;", &[])?
                .l()?;
            let error = Failure(2, format!("Couldn't read file {}. Error was: It doesn't exist.", text(env, &uri, "toString")?));
            if typed {
                use crate::java_stack_trace::Site;
                const SOURCE: &str = "org.broadinstitute.hellbender.engine.FeatureDataSource";
                let mut sites = vec![
                    Site::new("org.broadinstitute.hellbender.utils.io.IOUtils","assertFileIsReadable","IOUtils.java",839),
                    Site::new(SOURCE,"getCodecForFeatureInput","FeatureDataSource.java",396),
                    Site::new(SOURCE,"getFeatureReader","FeatureDataSource.java",373),
                    Site::new(SOURCE,"<init>","FeatureDataSource.java",319),
                    Site::new(SOURCE,"<init>","FeatureDataSource.java",291),
                ];
                if tag==Some("drivingVariantFile") {
                    sites.extend([Site::new("org.broadinstitute.hellbender.engine.VariantWalker","initializeDrivingVariants","VariantWalker.java",58),Site::new("org.broadinstitute.hellbender.engine.VariantWalkerBase","initializeFeatures","VariantWalkerBase.java",76)]);
                }else{
                    sites.extend([Site::new("org.broadinstitute.hellbender.engine.FeatureManager","addToFeatureSources","FeatureManager.java",245),Site::new("org.broadinstitute.hellbender.engine.FeatureManager","initializeFeatureSources","FeatureManager.java",208),Site::new("org.broadinstitute.hellbender.engine.FeatureManager","<init>","FeatureManager.java",155),Site::new("org.broadinstitute.hellbender.engine.VariantWalkerBase","initializeFeatures","VariantWalkerBase.java",75)]);
                }
                sites.push(Site::new("org.broadinstitute.hellbender.engine.GATKTool","onStartup","GATKTool.java",742));
                sites.extend(crate::gatk_tool::variantWalkerCallers(true));
                return Err(error.with_java_trace("org.broadinstitute.hellbender.exceptions.UserException$CouldNotReadInputFile", &sites));
            }
            return Err(error);
        }
        let reader = if typed {
            openVariantFeatureReader(env, &path, input)?
        } else {
            env.new_object(
                "htsjdk/variant/vcf/VCFFileReader",
                "(Ljava/nio/file/Path;Z)V",
                &[(&path).into(), false.into()],
            )?
        };
        let hasIndex = env.call_method(&reader, "isQueryable", "()Z", &[])?.z()?;
        FeatureReaderInput {
            reader,
            path,
            pathname,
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
            let name = tag.map(|t| format!("{t}:")).unwrap_or_default();
            return Err(Failure(2,format!("An index is required but was not found for file {name}{}. Support for unindexed block-compressed files has been temporarily disabled. Try running IndexFeatureFile on the input.",source.pathname)));
        }
    }
    Ok(source)
}

fn absoluteGenomicsDBURI(workspace: &str) -> String {
    if workspace.contains("://") {
        format!("gendb.{workspace}")
    } else {
        format!("gendb://{workspace}")
    }
}
/// FeatureDataSource.getGenomicsDBFeatureReader. GenomicsDB has a query interface and no Tribble index.
#[allow(non_snake_case)]
pub(crate) fn getGenomicsDBFeatureReader<'j>(
    env: &mut JNIEnv<'j>,
    ws: &str,
    tag: Option<&str>,
    reference: Option<&str>,
) -> HtsResult<(JObject<'j>, JObject<'j>, String)> {
    let rf = reference.ok_or_else(|| {
        Failure(
            2,
            "You must provide a reference if you want to load from GenomicsDB".into(),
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
        let name = tag.map(|s| format!("{s}:")).unwrap_or_default();
        let absolute = absoluteGenomicsDBURI(&workspace);
        return Err(Failure(
            2,
            format!("GenomicsDB workspace {name}{absolute} does not exist"),
        ));
    }
    let child = |env: &mut JNIEnv<'j>, filename: &str| -> HtsResult<String> {
        let child = env.new_string(filename)?;
        let p = env
            .call_method(
                &absolute_ws,
                "resolve",
                "(Ljava/lang/String;)Ljava/nio/file/Path;",
                &[(&child).into()],
            )?
            .l()?;
        let issue = if !exists(env, &p)? {
            Some("It doesn't exist.")
        } else if !env
            .call_static_method(
                "java/nio/file/Files",
                "isRegularFile",
                "(Ljava/nio/file/Path;[Ljava/nio/file/LinkOption;)Z",
                &[(&p).into(), (&options).into()],
            )?
            .z()?
        {
            Some("It isn't a regular file")
        } else if !env
            .call_static_method(
                "java/nio/file/Files",
                "isReadable",
                "(Ljava/nio/file/Path;)Z",
                &[(&p).into()],
            )?
            .z()?
        {
            Some("It is not readable, check the file permissions")
        } else {
            None
        };
        if let Some(msg) = issue {
            let uri = env.call_method(&p, "toUri", "()Ljava/net/URI;", &[])?.l()?;
            return Err(Failure(
                2,
                format!(
                    "Couldn't read file {}. Error was: {msg}",
                    text(env, &uri, "toString")?
                ),
            ));
        }
        if workspace.contains("://") {
            let uri = env.call_method(&p, "toUri", "()Ljava/net/URI;", &[])?.l()?;
            text(env, &uri, "toString")
        } else {
            text(env, &p, "toString")
        }
    };
    let callset = child(env, "callset.json")?;
    let vidmap = child(env, "vidmap.json")?;
    let header = child(env, "vcfheader.vcf")?;
    let reference = text(env, &absolute, "toString")?;
    let cfg = crate::gatk_genomicsdb_utils::createExportConfiguration(
        env, &workspace, &reference, &callset, &vidmap, &header,
    )?;
    let codec = env.new_object("htsjdk/variant/vcf/VCFCodec", "()V", &[])?;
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
    Ok((reader, path, workspace))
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
        let pathname = if text(env, &path_spec, "getScheme")? == "file" {
            let uri = env
                .call_method(&path_spec, "getURI", "()Ljava/net/URI;", &[])?
                .l()?;
            text(env, &uri, "getPath")?
        } else {
            text(env, &uri, "toString")?
        };
        return Err(Failure(2,format!("An index is required but was not found for file {input}:{pathname}. Support for unindexed block-compressed files has been temporarily disabled. Try running IndexFeatureFile on the input.")));
    }
    Ok(header)
}

pub(crate) struct IndexedFeatureSource {
    pub(crate) reader: GlobalRef,
    path: String,
    queryable: bool,
    pub(crate) dict: Option<GlobalRef>,
    pub(crate) cache: crate::feature_cache::FeatureCache,
}
impl IndexedFeatureSource {
    pub(crate) fn open(
        env: &mut JNIEnv,
        raw: &str,
        tag: Option<&str>,
        reference: Option<&str>,
    ) -> HtsResult<Self> {
        let FeatureReaderInput {
            reader,
            path,
            pathname: absolute_name,
            hasIndex: has_index,
            supportsRandomAccess: queryable,
        } = getFeatureReader(env, raw, tag, true, Some(GenomicsDBOptions { reference }))?;
        let header = env
            .call_method(&reader, "getHeader", "()Ljava/lang/Object;", &[])?
            .l()?;
        let dict = getSequenceDictionary(env, &header, &path, has_index)?;
        let dict = if dict.is_null() {
            None
        } else {
            Some(env.new_global_ref(&dict)?)
        };
        Ok(Self {
            reader: env.new_global_ref(&reader)?,
            path: absolute_name,
            queryable,
            dict,
            cache: Default::default(),
        })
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
        let end = loc
            .getEnd()
            .checked_add(1000)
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

pub(crate) fn featureAbsolutePath(env: &mut JNIEnv, input: &str) -> HtsResult<String> {
    if let Some(ws) = input
        .strip_prefix("gendb://")
        .or_else(|| input.strip_prefix("gendb."))
    {
        if ws.contains("://") {
            return Ok(absoluteGenomicsDBURI(ws));
        }
        let ws = env.new_string(ws)?;
        let file = env.new_object("java/io/File", "(Ljava/lang/String;)V", &[(&ws).into()])?;
        return Ok(absoluteGenomicsDBURI(&text(env, &file, "getAbsolutePath")?));
    }
    let path = env.new_object(
        "htsjdk/io/HtsPath",
        "(Ljava/lang/String;)V",
        &[(&env.new_string(input)?).into()],
    )?;
    let uri = env
        .call_method(&path, "getURI", "()Ljava/net/URI;", &[])?
        .l()?;
    if text(env, &path, "getScheme")? == "file" {
        return text(env, &uri, "getPath");
    }
    let nio = crate::reference_types::nio(env, &path)?;
    let absolute = env
        .call_method(nio, "toAbsolutePath", "()Ljava/nio/file/Path;", &[])?
        .l()?;
    let uri = env
        .call_method(absolute, "toUri", "()Ljava/net/URI;", &[])?
        .l()?;
    text(env, &uri, "toString")
}
