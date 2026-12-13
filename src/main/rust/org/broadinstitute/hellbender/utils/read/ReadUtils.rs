//! ReadUtils attribute validation and read-header validation.
#![allow(non_snake_case)]
use crate::{java_stack_trace::{AtJavaSite, Site}, reference_types::HtsResult};
use jni::JNIEnv;
pub(crate) fn assertAttributeNameIsLegal(
    env: &mut JNIEnv,
    attribute_name: Option<&str>,
) -> HtsResult<()> {
    let chars: Vec<_> = attribute_name.unwrap_or("").encode_utf16().collect();
    if chars.len() == 2
        && env
            .call_static_method(
                "java/lang/Character",
                "isLetter",
                "(C)Z",
                &[jni::objects::JValue::Char(chars[0])],
            )?
            .z()?
        && env
            .call_static_method(
                "java/lang/Character",
                "isLetterOrDigit",
                "(C)Z",
                &[jni::objects::JValue::Char(chars[1])],
            )?
            .z()?
    {
        return Ok(());
    }
    let message=format!("Read attribute {} invalid: attribute names must be non-null two-character Strings matching the pattern /[A-Za-z][A-Za-z0-9]/",attribute_name.unwrap_or("null"));
    env.throw_new("java/lang/IllegalArgumentException", message)?;
    Err(jni::errors::Error::JavaException).at_pending(
        env,
        Site::new(
            "org.broadinstitute.hellbender.utils.read.ReadUtils",
            "assertAttributeNameIsLegal",
            "ReadUtils.java",
            342,
        ),
    )
}

fn getReferenceIndex(read: &mut crate::sam_record_read::ReadData, header: &crate::read_walker::source::Header) -> HtsResult<i32> {
    if !read.mapped()? {
        return Ok(-1);
    }
    let contig = read.getContig()?;
    Ok(read
        .env
        .call_method(
            header.sam_header.as_obj(),
            "getSequenceIndex",
            "(Ljava/lang/String;)I",
            &[(&contig).into()],
        )?
        .i()?)
}

pub(crate) fn alignmentAgreesWithHeader(header: &crate::read_walker::source::Header, read: &mut crate::sam_record_read::ReadData) -> HtsResult<bool> {
    let index = getReferenceIndex(read, header)?;
    if read.mapped()? && index == -1 {
        return Ok(false);
    }
    let sequence = read
        .env
        .call_method(
            header.sam_header.as_obj(),
            "getSequence",
            "(I)Lhtsjdk/samtools/SAMSequenceRecord;",
            &[index.into()],
        )?
        .l()?;
    Ok(!read.mapped()?
        || read.getStart()?
            <= read
                .env
                .call_method(sequence, "getSequenceLength", "()I", &[])?
                .i()?)
}
