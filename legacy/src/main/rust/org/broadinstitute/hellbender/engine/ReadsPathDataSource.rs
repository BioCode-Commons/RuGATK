//! Local HTSJDK readers for ReadWalker and GetSampleName.
use crate::reference_types::get_sequences;
use crate::{
    reference_types::{dictionary, hts_path, nio, pending, text, Failure, HtsResult},
    sam_record_read::{Methods, ReadData},
};
use jni::{
    objects::{GlobalRef, JMethodID, JObject, JString},
    signature::{Primitive, ReturnType},
    JNIEnv,
};

pub(crate) struct Header {
    pub(crate) sam_header: GlobalRef,
    get_sequence_index: JMethodID,
    // The header and java.lang.String are immutable throughout each read traversal.
    last_sequence: std::cell::RefCell<Option<(GlobalRef, i32)>>,
    pub seqs: Vec<(String, i32)>,
    pub samples: Vec<Option<String>>,
}
impl Header {
    #[allow(non_snake_case)]
    pub(crate) fn cachedMappedSequenceIndex(
        &self,
        env: &mut JNIEnv,
        name: &JObject,
    ) -> HtsResult<Option<i32>> {
        if let Some((previous, index)) = &*self.last_sequence.borrow() {
            if env.is_same_object(previous.as_obj(), name)? {
                return Ok(Some(*index));
            }
        }
        Ok(None)
    }

    /// Called only for a mapped read after its coordinates have been validated.
    #[allow(non_snake_case)]
    pub(crate) fn getSequenceIndex(&self, env: &mut JNIEnv, name: &JObject) -> HtsResult<i32> {
        // SAFETY: resolved below as SAMFileHeader.getSequenceIndex(String):int on this header.
        let id = unsafe {
            env.call_method_unchecked(
                self.sam_header.as_obj(),
                self.get_sequence_index,
                ReturnType::Primitive(Primitive::Int),
                &[jni::sys::jvalue { l: name.as_raw() }],
            )
        }?
        .i()?;
        self.last_sequence
            .replace(Some((env.new_global_ref(name)?, id)));
        Ok(id)
    }
}
pub(crate) type Dictionary = Vec<(String, i32)>;
#[allow(non_snake_case)]
fn makeSamReaderFactory<'j>(
    env: &mut JNIEnv<'j>,
    reference: Option<&str>,
) -> HtsResult<JObject<'j>> {
    let cls = "htsjdk/samtools/SamReaderFactory";
    let factory = env
        .call_static_method(
            cls,
            "makeDefault",
            "()Lhtsjdk/samtools/SamReaderFactory;",
            &[],
        )?
        .l()?;
    let stringency = env
        .get_static_field(
            "htsjdk/samtools/ValidationStringency",
            "SILENT",
            "Lhtsjdk/samtools/ValidationStringency;",
        )?
        .l()?;
    env.call_method(
        &factory,
        "validationStringency",
        "(Lhtsjdk/samtools/ValidationStringency;)Lhtsjdk/samtools/SamReaderFactory;",
        &[(&stringency).into()],
    )?;
    if let Some(name) = reference {
        let p = hts_path(env, name)?;
        let path = nio(env, &p)?;
        env.call_method(
            &factory,
            "referenceSequence",
            "(Ljava/nio/file/Path;)Lhtsjdk/samtools/SamReaderFactory;",
            &[(&path).into()],
        )?;
    }
    Ok(factory)
}
#[allow(non_snake_case)]
pub(crate) fn getHeader(env: &mut JNIEnv, h: &JObject) -> HtsResult<Header> {
    let d = dictionary(env, h)?;
    let seqs = get_sequences(env, &d)?;
    let groups = env
        .call_method(h, "getReadGroups", "()Ljava/util/List;", &[])?
        .l()?;
    let n = env.call_method(&groups, "size", "()I", &[])?.i()?;
    let mut samples = Vec::with_capacity(n as usize);
    for i in 0..n {
        samples.push(env.with_local_frame(6, |env| -> HtsResult<_> {
            let g = env
                .call_method(&groups, "get", "(I)Ljava/lang/Object;", &[i.into()])?
                .l()?;
            let v = env
                .call_method(&g, "getSample", "()Ljava/lang/String;", &[])?
                .l()?;
            if v.is_null() {
                Ok(None)
            } else {
                let s = JString::from(v);
                let v: String = env.get_string(&s)?.into();
                Ok(Some(v))
            }
        })?)
    }
    Ok(Header {
        seqs,
        samples,
        sam_header: env.new_global_ref(h)?,
        get_sequence_index: env.get_method_id(
            "htsjdk/samtools/SAMFileHeader",
            "getSequenceIndex",
            "(Ljava/lang/String;)I",
        )?,
        last_sequence: Default::default(),
    })
}
fn close(env: &mut JNIEnv, obj: &JObject) -> HtsResult<()> {
    env.call_method(obj, "close", "()V", &[])
        .map(|_| ())
        .map_err(|e| pending(env, e.into()))
}
fn reference_dictionary(env: &mut JNIEnv, name: &str) -> HtsResult<Dictionary> {
    let h = hts_path(env, name)?;
    let p = nio(env, &h)?;
    let reader = env
        .call_static_method(
            "htsjdk/samtools/reference/ReferenceSequenceFileFactory",
            "getReferenceSequenceFile",
            "(Ljava/nio/file/Path;)Lhtsjdk/samtools/reference/ReferenceSequenceFile;",
            &[(&p).into()],
        )?
        .l()?;
    let result = (|| -> HtsResult<_> {
        if !env.call_method(&reader, "isIndexed", "()Z", &[])?.z()? {
            return Err(Failure(1, "reference FASTA must have an index".into()));
        }
        let d = dictionary(env, &reader)?;
        if d.is_null() || env.call_method(&d, "isEmpty", "()Z", &[])?.z()? {
            return Err(Failure(1, "reference FASTA must have a dictionary".into()));
        }
        get_sequences(env, &d)
    })()
    .map_err(|e| pending(env, e));
    let closed = close(env, &reader);
    let d = result?;
    closed?;
    Ok(d)
}
fn records(
    env: &mut JNIEnv,
    it: JObject,
    visit: &mut dyn FnMut(&mut ReadData) -> HtsResult<()>,
) -> HtsResult<()> {
    let result = (|| -> HtsResult<()> {
        let methods = Methods::new(env)?;
        let has = env.get_method_id("java/util/Iterator", "hasNext", "()Z")?;
        let next = env.get_method_id("java/util/Iterator", "next", "()Ljava/lang/Object;")?;
        // SAFETY: SamReader.iterator returns a java.util.Iterator of SAMRecord. Both method IDs are resolved for the specified signatures.
        while unsafe {
            env.call_method_unchecked(&it, has, ReturnType::Primitive(Primitive::Boolean), &[])
        }?
        .z()?
        {
            env.with_local_frame(40, |env| -> HtsResult<()> {
                let obj = unsafe { env.call_method_unchecked(&it, next, ReturnType::Object, &[]) }?
                    .l()?;
                visit(&mut ReadData::new(env, &methods, obj)?)
            })?;
        }
        Ok(())
    })()
    .map_err(|e| pending(env, e));
    let closed = close(env, &it);
    result.and(closed)
}
type Visitor<'a> = dyn FnMut(&mut ReadData, &Header) -> HtsResult<()> + 'a;
#[allow(non_snake_case)]
fn createHeaderMerger<'j>(env: &mut JNIEnv<'j>, headers: &[JObject<'j>]) -> HtsResult<JObject<'j>> {
    let list = env.new_object("java/util/ArrayList", "()V", &[])?;
    let mut order = JObject::null();
    for header in headers {
        env.call_method(&list, "add", "(Ljava/lang/Object;)Z", &[header.into()])?;
        let current = env
            .call_method(
                header,
                "getSortOrder",
                "()Lhtsjdk/samtools/SAMFileHeader$SortOrder;",
                &[],
            )?
            .l()?;
        if order.is_null() {
            order = current
        } else if !env.is_same_object(&order, &current)? {
            order = env
                .get_static_field(
                    "htsjdk/samtools/SAMFileHeader$SortOrder",
                    "unsorted",
                    "Lhtsjdk/samtools/SAMFileHeader$SortOrder;",
                )?
                .l()?;
        }
    }
    Ok(env.new_object(
        "htsjdk/samtools/SamFileHeaderMerger",
        "(Lhtsjdk/samtools/SAMFileHeader$SortOrder;Ljava/util/Collection;Z)V",
        &[(&order).into(), (&list).into(), true.into()],
    )?)
}
#[allow(non_snake_case)]
fn prepareIteratorsForTraversal<'j>(
    env: &mut JNIEnv<'j>,
    readers: &[JObject<'j>],
    merger: Option<&JObject>,
) -> HtsResult<JObject<'j>> {
    use crate::java_stack_trace::{AtJavaSite, Site};
    let site = |line| {
        Site::new(
            "org.broadinstitute.hellbender.engine.ReadsPathDataSource",
            "prepareIteratorsForTraversal",
            "ReadsPathDataSource.java",
            line,
        )
    };
    let iterator = |env: &mut JNIEnv<'j>, r: &JObject| -> HtsResult<JObject<'j>> {
        Ok(env
            .call_method(r, "iterator", "()Lhtsjdk/samtools/SAMRecordIterator;", &[])
            .at_pending(env, site(418))?
            .l()?)
    };
    let Some(merger) = merger else {
        return iterator(env, &readers[0]);
    };
    let map = env.new_object("java/util/LinkedHashMap", "()V", &[])?;
    for r in readers {
        let it = iterator(env, r)?;
        env.call_method(
            &map,
            "put",
            "(Ljava/lang/Object;Ljava/lang/Object;)Ljava/lang/Object;",
            &[r.into(), (&it).into()],
        )?;
    }
    env.new_object(
        "htsjdk/samtools/MergingSamRecordIterator",
        "(Lhtsjdk/samtools/SamFileHeaderMerger;Ljava/util/Map;Z)V",
        &[merger.into(), (&map).into(), true.into()],
    )
    .at_pending(env, site(429))
}
pub(super) fn traverse(
    env: &mut JNIEnv,
    inputs: &[&str],
    reference: Option<&str>,
    visitor: Option<&mut Visitor>,
) -> HtsResult<Header> {
    let factory = makeSamReaderFactory(env, reference)?;
    let mut readers = Vec::with_capacity(inputs.len());
    let mut headers = Vec::with_capacity(inputs.len());
    let mut cram = false;
    let result = (|| -> HtsResult<_> {
        let cram_type = env
            .get_static_field(
                "htsjdk/samtools/SamReader$Type",
                "CRAM_TYPE",
                "Lhtsjdk/samtools/SamReader$Type;",
            )?
            .l()?;
        for &input in inputs {
            let raw = hts_path(env, input)?;
            let path = nio(env, &raw)?;
            if !crate::reference_types::exists(env,&path)? {
                let uri=env.call_method(&path,"toUri","()Ljava/net/URI;",&[])?.l()?;
                let uri=text(env,&uri,"toString")?;
                return Err(Failure(2,format!("Couldn't read file. Error was: {input} with exception: Cannot read non-existent file: {uri}")));
            }
            let reader = env
                .call_method(
                    &factory,
                    "open",
                    "(Ljava/nio/file/Path;)Lhtsjdk/samtools/SamReader;",
                    &[(&path).into()],
                )?
                .l()?;
            readers.push(reader);
            let reader = readers.last().expect("reader opened");
            let kind = env
                .call_method(reader, "type", "()Lhtsjdk/samtools/SamReader$Type;", &[])?
                .l()?;
            if env.is_same_object(&kind, &cram_type)? {
                cram = true;
                if reference.is_none() {
                    return Err(Failure(2,"A reference file is required when using CRAM files.  A reference is specified with the -R command line argument.".into()));
                }
            }
            headers.push(
                env.call_method(
                    reader,
                    "getFileHeader",
                    "()Lhtsjdk/samtools/SAMFileHeader;",
                    &[],
                )?
                .l()?,
            );
        }
        let merger = if readers.len() > 1 {
            Some(createHeaderMerger(env, &headers)?)
        } else {
            None
        };
        let merged;
        let header = if let Some(m) = &merger {
            merged = env
                .call_method(
                    m,
                    "getMergedHeader",
                    "()Lhtsjdk/samtools/SAMFileHeader;",
                    &[],
                )?
                .l()?;
            &merged
        } else {
            &headers[0]
        };
        let header = getHeader(env, header)?;
        if let Some(path) = reference {
            super::validate_dictionary(&reference_dictionary(env, path)?, &header, cram)?;
        }
        if let Some(visit) = visitor {
            let it = prepareIteratorsForTraversal(env, &readers, merger.as_ref())?;
            records(env, it, &mut |r| visit(r, &header))?
        }
        Ok(header)
    })()
    .map_err(|e| pending(env, e));
    let mut closed = Ok(());
    for reader in readers {
        let next = close(env, &reader);
        if closed.is_ok() {
            closed = next
        }
    }
    let header = result?;
    closed?;
    Ok(header)
}

#[cfg(feature = "htsjdk-jni")]
pub(crate) mod jni_source {
    #![allow(non_snake_case)]
    use crate::reference_types::{pending, Failure, HtsResult as Result};
    use jni::{objects::JObject, JNIEnv};

    pub(crate) struct ReadsPathDataSource<'j> {
        pub(super) readers: Vec<JObject<'j>>,
        pub(super) header_merger: Option<JObject<'j>>,
    }
    impl<'j> ReadsPathDataSource<'j> {
        pub(crate) fn new(
            env: &mut JNIEnv<'j>,
            inputs: &[JObject<'j>],
            factory: &JObject,
            indices: &[JObject],
            cloud_data: i32,
            cloud_index: i32,
        ) -> Result<Self> {
            if !indices.is_empty() && indices.len() != inputs.len() {
                return Err(Failure(2, format!("Must have the same number of BAM/CRAM/SAM paths and indices. Saw {} BAM/CRAM/SAMs but {} indices",inputs.len(), indices.len())));
            }
            let mut source = Self {
                readers: Vec::with_capacity(inputs.len()),
                header_merger: None,
            };
            let opened = (|| -> Result<()> {
                for (i, path) in inputs.iter().enumerate() {
                    if let Err(error) = env.call_static_method(
                        "htsjdk/samtools/util/IOUtil",
                        "assertFileIsReadable",
                        "(Ljava/nio/file/Path;)V",
                        &[path.into()],
                    ) {
                        if !env.exception_check()? {
                            return Err(error.into());
                        }
                        let thrown = env.exception_occurred()?;
                        env.exception_clear()?;
                        if !env.is_instance_of(&thrown, "htsjdk/samtools/SAMException")? && !env.is_instance_of(&thrown,"java/lang/IllegalArgumentException")? {
                            env.throw(thrown)?;
                            return Err(error.into());
                        }
                        let message = env
                            .call_method(&thrown, "getMessage", "()Ljava/lang/String;", &[])?
                            .l()?;
                        let reason = if message.is_null() {
                            let cls = env
                                .call_method(&thrown, "getClass", "()Ljava/lang/Class;", &[])?
                                .l()?;
                            crate::reference_types::text(env, &cls, "getName")?
                        } else {
                            let value = jni::objects::JString::from(message);
                            let text: String = env.get_string(&value)?.into();
                            text
                        };
                        let name = crate::reference_types::text(env, path, "toString")?;
                        return Err(Failure(
                            2,
                            format!(
                                "Couldn't read file. Error was: {name} with exception: {reason}"
                            ),
                        ));
                    }
                    let data_wrap=crate::bucket_utils::getPrefetchingWrapper(env,path,cloud_data)?;
                    let explicit=indices.get(i);
                    let index_wrap=crate::bucket_utils::getPrefetchingWrapper(env,explicit.unwrap_or(path),if cloud_index<0 {cloud_data}else{cloud_index})?;
                    let (opened_reader, open_line) = if let Some(index) = explicit {
                        let src=env.call_static_method("htsjdk/samtools/SamInputResource","of","(Ljava/nio/file/Path;Ljava/util/function/Function;)Lhtsjdk/samtools/SamInputResource;",&[path.into(),(&data_wrap).into()])?.l()?;
                        env.call_method(&src,"index","(Ljava/nio/file/Path;Ljava/util/function/Function;)Lhtsjdk/samtools/SamInputResource;",&[index.into(),(&index_wrap).into()])?;
                        (env.call_method(factory,"open","(Lhtsjdk/samtools/SamInputResource;)Lhtsjdk/samtools/SamReader;",&[(&src).into()]), 251)
                    } else {
                        (env.call_method(factory,"open","(Ljava/nio/file/Path;Ljava/util/function/Function;Ljava/util/function/Function;)Lhtsjdk/samtools/SamReader;",&[path.into(),(&data_wrap).into(),(&index_wrap).into()]), 245)
                    };
                    let reader = opened_reader.map_err(|error| {
                        use crate::java_stack_trace::{self, CallerScope, Site};
                        const CLASS: &str = "org.broadinstitute.hellbender.engine.ReadsPathDataSource";
                        let mut frames = vec![
                            Site::new(CLASS, "<init>", "ReadsPathDataSource.java", open_line),
                            Site::new(CLASS, "<init>", "ReadsPathDataSource.java", 181),
                        ];
                        frames.extend(CallerScope::frames());
                        java_stack_trace::diagnostic(env, error.into(), &frames)
                    })?.l()?;
                    env.call_method(&reader, "hasIndex", "()Z", &[])?;
                    source.readers.push(reader);
                }
                if inputs.len() > 1 {
                    source.header_merger = Some(source.createHeaderMerger(env)?);
                }
                Ok(())
            })()
            .map_err(|e| pending(env, e));
            if let Err(error) = opened {
                let _ = source.close(env);
                return Err(error);
            }
            Ok(source)
        }
        fn createHeaderMerger(&self, env: &mut JNIEnv<'j>) -> Result<JObject<'j>> {
            let mut headers = Vec::with_capacity(self.readers.len());
            for reader in &self.readers {
                headers.push(
                    env.call_method(
                        reader,
                        "getFileHeader",
                        "()Lhtsjdk/samtools/SAMFileHeader;",
                        &[],
                    )?
                    .l()?,
                );
            }
            super::createHeaderMerger(env, &headers)
        }
        pub(crate) fn getHeader(&self, env: &mut JNIEnv<'j>) -> Result<JObject<'j>> {
            if let Some(merger) = &self.header_merger {
                Ok(env
                    .call_method(
                        merger,
                        "getMergedHeader",
                        "()Lhtsjdk/samtools/SAMFileHeader;",
                        &[],
                    )?
                    .l()?)
            } else {
                Ok(env
                    .call_method(
                        &self.readers[0],
                        "getFileHeader",
                        "()Lhtsjdk/samtools/SAMFileHeader;",
                        &[],
                    )?
                    .l()?)
            }
        }
        pub(crate) fn close(self, env: &mut JNIEnv) -> Result<()> {
            let mut result = Ok(());
            for reader in self.readers {
                if let Err(problem) = super::close(env, &reader) {
                    if result.is_ok() {
                        result = Err(problem);
                    }
                }
            }
            result
        }
    }
}

impl<'j> jni_source::ReadsPathDataSource<'j> {
    #[allow(non_snake_case)]
    pub(crate) fn setTraversalBounds(&self, env: &mut JNIEnv, paths: &[String]) -> HtsResult<()> {
        let mut missing = Vec::new();
        for (reader, path) in self.readers.iter().zip(paths) {
            if !env.call_method(reader, "hasIndex", "()Z", &[])?.z()? {
                let hp = crate::gatk_path::parse(env,"input",path,None)?;
                let p = crate::reference_types::nio(env, &hp)?;
                missing.push(format!(
                    "samtools index {}",
                    crate::reference_types::text(env, &p, "toString")?
                ));
            }
        }
        if !missing.is_empty() {
            return Err(Failure(2,format!("Traversal by intervals was requested but some input files are not indexed.\nPlease index all input files:\n\n{}\n",missing.join("\n"))));
        }
        Ok(())
    }
    pub(crate) fn records(
        &self,
        env: &mut JNIEnv<'j>,
        bounds: Option<&crate::gatk_tool::TraversalBounds>,
        visit: &mut dyn FnMut(&mut ReadData) -> HtsResult<()>,
    ) -> HtsResult<()> {
        if let Some((intervals, unmapped)) = bounds {
            if !intervals.is_empty() {
                self.query(env, Some(intervals), visit)?;
            }
            if *unmapped {
                self.query(env, None, visit)?;
            }
            Ok(())
        } else {
            use crate::java_stack_trace::{self, AtJavaSite, CallerScope, Site};
            let it = prepareIteratorsForTraversal(env, &self.readers, self.header_merger.as_ref())
                .at_pending(env,Site::new("org.broadinstitute.hellbender.engine.ReadsPathDataSource","iterator","ReadsPathDataSource.java",336))
                .map_err(|e|{
                    if !env.exception_check().unwrap_or(false){return e;}
                    let captured=(||->HtsResult<()>{
                        let original=env.exception_occurred()?;env.exception_clear()?;
                        let frame=crate::jexl_expression_read_tag_value_filter::iterable_spliterator_frame(env)?;
                        env.throw(original)?;java_stack_trace::append_external(env,frame.as_obj())
                    })();
                    if let Err(error)=captured{return pending(env,error);}
                    let mut frames=vec![Site::new("org.broadinstitute.hellbender.utils.Utils","stream","Utils.java",1182),Site::new("org.broadinstitute.hellbender.engine.GATKTool","getTransformedReadStream","GATKTool.java",393)];
                    for mut site in CallerScope::frames(){
                        if site.class=="org.broadinstitute.hellbender.engine.ReadWalker" && site.method=="traverse"{site.line=97;}
                        frames.push(site);
                    }
                    java_stack_trace::diagnostic(env,e,&frames)
                })?;
            records(env, it, visit)
        }
    }
    fn query(
        &self,
        env: &mut JNIEnv,
        intervals: Option<&[(String, i32, i32)]>,
        visit: &mut dyn FnMut(&mut ReadData) -> HtsResult<()>,
    ) -> HtsResult<()> {
        let map = env.new_object("java/util/LinkedHashMap", "()V", &[])?;
        for reader in &self.readers {
            let it = if let Some(intervals) = intervals {
                let header = env
                    .call_method(
                        reader,
                        "getFileHeader",
                        "()Lhtsjdk/samtools/SAMFileHeader;",
                        &[],
                    )?
                    .l()?;
                let dict = crate::reference_types::dictionary(env, &header)?;
                let seqs = crate::reference_types::get_sequences(env, &dict)?;
                let mut contained = Vec::new();
                for (name, start, end) in intervals {
                    let index = env.new_string(name)?;
                    let id = env
                        .call_method(
                            &dict,
                            "getSequenceIndex",
                            "(Ljava/lang/String;)I",
                            &[(&index).into()],
                        )?
                        .i()?;
                    if self.header_merger.is_some() {
                        if id < 0 || *end > seqs[id as usize].1 {
                            continue;
                        }
                    } else if id < 0 {
                        return Err(Failure(
                            2,
                            format!("Contig {name} not present in reads sequence dictionary"),
                        ));
                    }
                    contained.push((id, *start, *end));
                }
                if contained.is_empty() {
                    continue;
                }
                let arr = env.new_object_array(
                    contained.len() as i32,
                    "htsjdk/samtools/QueryInterval",
                    JObject::null(),
                )?;
                for (i, (id, start, end)) in contained.into_iter().enumerate() {
                    let q = env.new_object(
                        "htsjdk/samtools/QueryInterval",
                        "(III)V",
                        &[id.into(), start.into(), end.into()],
                    )?;
                    env.set_object_array_element(&arr, i as i32, &q)?;
                    env.delete_local_ref(q)?;
                }
                let optimized = env
                    .call_static_method(
                        "htsjdk/samtools/QueryInterval",
                        "optimizeIntervals",
                        "([Lhtsjdk/samtools/QueryInterval;)[Lhtsjdk/samtools/QueryInterval;",
                        &[(&arr).into()],
                    )?
                    .l()?;
                env.call_method(
                    reader,
                    "queryOverlapping",
                    "([Lhtsjdk/samtools/QueryInterval;)Lhtsjdk/samtools/SAMRecordIterator;",
                    &[(&optimized).into()],
                )?
                .l()?
            } else {
                env.call_method(
                    reader,
                    "queryUnmapped",
                    "()Lhtsjdk/samtools/SAMRecordIterator;",
                    &[],
                )?
                .l()?
            };
            if self.header_merger.is_none() {
                return records(env, it, visit);
            }
            env.call_method(
                &map,
                "put",
                "(Ljava/lang/Object;Ljava/lang/Object;)Ljava/lang/Object;",
                &[reader.into(), (&it).into()],
            )?;
        }
        if env.call_method(&map, "isEmpty", "()Z", &[])?.z()? {
            return Ok(());
        }
        let merger = self.header_merger.as_ref().expect("multiple readers");
        let it = env.new_object(
            "htsjdk/samtools/MergingSamRecordIterator",
            "(Lhtsjdk/samtools/SamFileHeaderMerger;Ljava/util/Map;Z)V",
            &[merger.into(), (&map).into(), true.into()],
        )?;
        records(env, it, visit)
    }
}
