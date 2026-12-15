//! Sample-name collection from the original HTSJDK headers.
#![allow(non_snake_case)]
use crate::gatk_variant_context_utils::{mergedSampleName, GenotypeMergeType};
use jni::{errors::Result, objects::JObject, JNIEnv};

pub fn getSortedSampleSet<'j>(
    env: &mut JNIEnv<'j>,
    headers: &JObject,
    mergeOption: Option<GenotypeMergeType>,
) -> Result<JObject<'j>> {
    let sorted = env.new_object("java/util/TreeSet", "()V", &[])?;
    let entries = env
        .call_method(headers, "entrySet", "()Ljava/util/Set;", &[])?
        .l()?;
    let it = env
        .call_method(entries, "iterator", "()Ljava/util/Iterator;", &[])?
        .l()?;
    while env.call_method(&it, "hasNext", "()Z", &[])?.z()? {
        env.with_local_frame(16, |env| -> Result<()> {
            let entry = env
                .call_method(&it, "next", "()Ljava/lang/Object;", &[])?
                .l()?;
            let header = env
                .call_method(&entry, "getValue", "()Ljava/lang/Object;", &[])?
                .l()?;
            let names = env
                .call_method(header, "getGenotypeSamples", "()Ljava/util/List;", &[])?
                .l()?;
            if mergeOption != Some(GenotypeMergeType::UNIQUIFY) {
                env.call_method(
                    &sorted,
                    "addAll",
                    "(Ljava/util/Collection;)Z",
                    &[(&names).into()],
                )?;
                return Ok(());
            }
            let track = env
                .call_method(&entry, "getKey", "()Ljava/lang/Object;", &[])?
                .l()?;
            let samples = env
                .call_method(names, "iterator", "()Ljava/util/Iterator;", &[])?
                .l()?;
            while env.call_method(&samples, "hasNext", "()Z", &[])?.z()? {
                env.with_local_frame(12, |env| -> Result<()> {
                    let name = env
                        .call_method(&samples, "next", "()Ljava/lang/Object;", &[])?
                        .l()?;
                    let qualified = mergedSampleName(env, &track, &name, true)?;
                    env.call_method(
                        &sorted,
                        "add",
                        "(Ljava/lang/Object;)Z",
                        &[(&qualified).into()],
                    )?;
                    Ok(())
                })?;
            }
            Ok(())
        })?;
    }
    Ok(sorted)
}

pub fn updateHeaderContigLines<'j>(
    env: &mut JNIEnv<'j>,
    oldLines: &JObject,
    path: &JObject,
    dict: &JObject,
    referenceNameOnly: bool,
) -> Result<JObject<'j>> {
    if oldLines.is_null() {
        return crate::annotation_trace::null_error(
            env,
            r#"Cannot invoke "java.util.Set.size()" because "oldLines" is null"#,
        );
    }
    let n = env.call_method(oldLines, "size", "()I", &[])?.i()?;
    let lines = env.new_object("java/util/LinkedHashSet", "(I)V", &[n.into()])?;
    let it = env
        .call_method(oldLines, "iterator", "()Ljava/util/Iterator;", &[])?
        .l()?;
    let ref_key = env.new_string("reference")?;
    while env.call_method(&it, "hasNext", "()Z", &[])?.z()? {
        env.with_local_frame(8, |env| -> Result<()> {
            let line = env
                .call_method(&it, "next", "()Ljava/lang/Object;", &[])?
                .l()?;
            if env.is_instance_of(&line, "htsjdk/variant/vcf/VCFContigHeaderLine")? {
                return Ok(());
            }
            let k = env
                .call_method(&line, "getKey", "()Ljava/lang/String;", &[])?
                .l()?;
            if !env
                .call_method(k, "equals", "(Ljava/lang/Object;)Z", &[(&ref_key).into()])?
                .z()?
            {
                env.call_method(&lines, "add", "(Ljava/lang/Object;)Z", &[(&line).into()])?;
            }
            Ok(())
        })?;
    }
    let assembly = if path.is_null() {
        JObject::null()
    } else {
        let file = env
            .call_method(path, "getFileName", "()Ljava/nio/file/Path;", &[])?
            .l()?;
        env.call_method(file, "toString", "()Ljava/lang/String;", &[])?
            .l()?
    };
    if dict.is_null() {
        return crate::annotation_trace::null_error(
            env,
            r#"Cannot invoke "htsjdk.samtools.SAMSequenceDictionary.getSequences()" because "refDict" is null"#,
        );
    }
    let contigs = env
        .call_method(dict, "getSequences", "()Ljava/util/List;", &[])?
        .l()?;
    let it = env
        .call_method(contigs, "iterator", "()Ljava/util/Iterator;", &[])?
        .l()?;
    while env.call_method(&it, "hasNext", "()Z", &[])?.z()? {
        env.with_local_frame(16, |env| -> Result<()> {
            let contig = env
                .call_method(&it, "next", "()Ljava/lang/Object;", &[])?
                .l()?;
            let line = makeContigHeaderLine(env, &contig, &assembly)?;
            env.call_method(&lines, "add", "(Ljava/lang/Object;)Z", &[(&line).into()])?;
            Ok(())
        })?;
    }
    if !path.is_null() {
        let value = if referenceNameOnly {
            let i = env
                .call_method(&assembly, "lastIndexOf", "(I)I", &[i32::from(b'.').into()])?
                .i()?;
            if i < 0 {
                assembly
            } else {
                env.call_method(
                    &assembly,
                    "substring",
                    "(II)Ljava/lang/String;",
                    &[0_i32.into(), i.into()],
                )?
                .l()?
            }
        } else {
            let uri = env
                .call_method(path, "toUri", "()Ljava/net/URI;", &[])?
                .l()?;
            env.call_method(uri, "toString", "()Ljava/lang/String;", &[])?
                .l()?
        };
        let line = env.new_object(
            "htsjdk/variant/vcf/VCFHeaderLine",
            "(Ljava/lang/String;Ljava/lang/String;)V",
            &[(&ref_key).into(), (&value).into()],
        )?;
        env.call_method(&lines, "add", "(Ljava/lang/Object;)Z", &[(&line).into()])?;
    }
    Ok(lines)
}

fn makeContigHeaderLine<'j>(
    env: &mut JNIEnv<'j>,
    contig: &JObject,
    assembly: &JObject,
) -> Result<JObject<'j>> {
    let map = env.new_object("java/util/LinkedHashMap", "(I)V", &[3_i32.into()])?;
    let name = env
        .call_method(contig, "getSequenceName", "()Ljava/lang/String;", &[])?
        .l()?;
    let length = env
        .call_method(contig, "getSequenceLength", "()I", &[])?
        .i()?;
    let length = env
        .call_static_method(
            "java/lang/String",
            "valueOf",
            "(I)Ljava/lang/String;",
            &[length.into()],
        )?
        .l()?;
    for (key, v) in [("ID", &name), ("length", &length), ("assembly", assembly)] {
        if key == "assembly" && v.is_null() {
            continue;
        }
        let k = env.new_string(key)?;
        env.call_method(
            &map,
            "put",
            "(Ljava/lang/Object;Ljava/lang/Object;)Ljava/lang/Object;",
            &[(&k).into(), v.into()],
        )?;
    }
    let index = env
        .call_method(contig, "getSequenceIndex", "()I", &[])?
        .i()?;
    env.new_object(
        "htsjdk/variant/vcf/VCFContigHeaderLine",
        "(Ljava/util/Map;I)V",
        &[(&map).into(), index.into()],
    )
}
