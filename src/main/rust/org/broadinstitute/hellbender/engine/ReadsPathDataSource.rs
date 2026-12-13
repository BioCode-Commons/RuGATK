//! Local HTSJDK readers for ReadWalker and GetSampleName.
use crate::{
    reference_types::{dictionary, hts_path, nio, pending, text, Failure, HtsResult},
    sam_record_read::{Methods, ReadData},
};
use jni::{
    objects::{JObject, JString},
    signature::{Primitive, ReturnType},
    JNIEnv,
};

#[derive(Default)]
pub(crate) struct Header {
    pub seqs: Vec<(String, i32)>,
    pub samples: Vec<Option<String>>,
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
fn get_sequences(env: &mut JNIEnv, dict: &JObject) -> HtsResult<Vec<(String, i32)>> {
    let n = env.call_method(dict, "size", "()I", &[])?.i()?;
    let mut records = Vec::with_capacity(n as usize);
    for i in 0..n {
        records.push(env.with_local_frame(8, |env| -> HtsResult<_> {
            let s = env
                .call_method(
                    dict,
                    "getSequence",
                    "(I)Lhtsjdk/samtools/SAMSequenceRecord;",
                    &[i.into()],
                )?
                .l()?;
            Ok((
                text(env, &s, "getSequenceName")?,
                env.call_method(&s, "getSequenceLength", "()I", &[])?.i()?,
            ))
        })?);
    }
    Ok(records)
}
#[allow(non_snake_case)]
fn getHeader(env: &mut JNIEnv, h: &JObject) -> HtsResult<Header> {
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
    Ok(Header { seqs, samples })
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
    let iterator = |env: &mut JNIEnv<'j>, r: &JObject| -> HtsResult<JObject<'j>> {
        Ok(env
            .call_method(r, "iterator", "()Lhtsjdk/samtools/SAMRecordIterator;", &[])?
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
    Ok(env.new_object(
        "htsjdk/samtools/MergingSamRecordIterator",
        "(Lhtsjdk/samtools/SamFileHeaderMerger;Ljava/util/Map;Z)V",
        &[merger.into(), (&map).into(), true.into()],
    )?)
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
