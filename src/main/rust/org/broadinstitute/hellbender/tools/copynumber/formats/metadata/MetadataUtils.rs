//! Read the distinct sample name and the original sequence dictionary from a SAM header.
#![allow(non_snake_case)]
use crate::{
    copy_number_argument_validation_utils::illegalArgument, reference_types::HtsResult,
    simple_sample_locatable_metadata::SimpleSampleLocatableMetadata,
};
use jni::{
    objects::{JObject, JString},
    JNIEnv,
};

use crate::java_stack_trace::Site;

fn metadataSite(method: &'static str, line: i32) -> Site {
    Site::new(
        "org.broadinstitute.hellbender.tools.copynumber.formats.metadata.MetadataUtils",
        method,
        "MetadataUtils.java",
        line,
    )
}

fn readSampleName(env: &mut JNIEnv, header: &JObject) -> HtsResult<Option<String>> {
    let groups = env
        .call_method(header, "getReadGroups", "()Ljava/util/List;", &[])?
        .l()?;
    let size = env.call_method(&groups, "size", "()I", &[])?.i()?;
    if size == 0 {
        return Err(illegalArgument(
            "The collection is empty: The input header does not contain any read groups.  Cannot determine a sample name.",
        ).at_runtime(&[Site::new("org.broadinstitute.hellbender.utils.Utils","nonEmpty","Utils.java",674),metadataSite("readSampleName",23)]));
    }
    let mut names = Vec::new();
    for i in 0..size {
        let sample = env.with_local_frame(4, |env| -> HtsResult<_> {
            let group = env
                .call_method(&groups, "get", "(I)Ljava/lang/Object;", &[i.into()])?
                .l()?;
            let sample = env
                .call_method(group, "getSample", "()Ljava/lang/String;", &[])?
                .l()?;
            if sample.is_null() {
                Ok(None)
            } else {
                Ok(Some(String::from(env.get_string(&JString::from(sample))?)))
            }
        })?;
        if !names.contains(&sample) {
            names.push(sample);
        }
    }
    if names.len() > 1 {
        let joined = names
            .iter()
            .map(|x| x.as_deref().unwrap_or_default())
            .collect::<Vec<_>>()
            .join(", ");
        return Err(illegalArgument(format!(
            "The input header contains more than one unique sample name: {joined}"
        ))
        .at_runtime(&[metadataSite("readSampleName", 26)]));
    }
    names
        .pop()
        .ok_or_else(|| illegalArgument("The input header does not contain a sample name."))
}

pub(crate) fn fromHeader(
    env: &mut JNIEnv,
    header: &JObject,
) -> HtsResult<SimpleSampleLocatableMetadata> {
    let name = readSampleName(env, header).map_err(|e| metadataSite("fromHeader", 46).native(e))?;
    let dict = env
        .call_method(
            header,
            "getSequenceDictionary",
            "()Lhtsjdk/samtools/SAMSequenceDictionary;",
            &[],
        )?
        .l()?;
    SimpleSampleLocatableMetadata::new(env, name.as_deref(), &dict)
}
