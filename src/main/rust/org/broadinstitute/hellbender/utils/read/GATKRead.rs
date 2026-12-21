//! Default GATKRead methods shared by SAMRecord-backed adapters.
#![allow(non_snake_case)]
use crate::{instance_method::invoke, reference_types::HtsResult};
use jni::{objects::JObject, JNIEnv};

/// Mirror the original JDK formatting and locale even for an unmapped read.
pub fn commonToString<'j>(
    env: &mut JNIEnv<'j>,
    record: &JObject,
) -> HtsResult<jni::objects::JString<'j>> {
    let mut unmapped = invoke!(env, record, "getReadUnmappedFlag", "()Z", &[])?.z()?
        || crate::read_utils::readHasNoAssignedPosition(env, record)?;
    if !unmapped {
        let cigar = invoke!(env, record, "getCigar", "()Lhtsjdk/samtools/Cigar;", &[])?.l()?;
        unmapped = cigar.is_null() || invoke!(env, &cigar, "isEmpty", "()Z", &[])?.z()?;
    }
    let name = invoke!(env, record, "getReadName", "()Ljava/lang/String;", &[])?.l()?;
    if unmapped {
        return crate::logging_utils::formatJava(env, "%s UNMAPPED", &[&name]);
    }
    let contig = invoke!(env, record, "getReferenceName", "()Ljava/lang/String;", &[])?.l()?;
    let start = invoke!(env, record, "getAlignmentStart", "()I", &[])?.i()?;
    let start = env
        .call_static_method(
            "java/lang/Integer",
            "valueOf",
            "(I)Ljava/lang/Integer;",
            &[start.into()],
        )?
        .l()?;
    let end = invoke!(env, record, "getAlignmentEnd", "()I", &[])?.i()?;
    let end = env
        .call_static_method(
            "java/lang/Integer",
            "valueOf",
            "(I)Ljava/lang/Integer;",
            &[end.into()],
        )?
        .l()?;
    crate::logging_utils::formatJava(env, "%s %s:%d-%d", &[&name, &contig, &start, &end])
}
