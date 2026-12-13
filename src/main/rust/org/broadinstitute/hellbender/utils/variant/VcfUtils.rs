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
