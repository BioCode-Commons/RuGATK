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

/// The JVM entry point allocates the original TreeSet and obtains the header's
/// iterator before entering Rust. Keep the JDK's UTF-16 ordering and the actual
/// HTSJDK objects, including the identities of the first equal sample strings.
pub fn getSamplesFromHeader<'j>(
    env: &mut JNIEnv<'j>,
    samples: jni::objects::JObject<'j>,
    read_groups: jni::objects::JObject<'j>,
) -> jni::errors::Result<jni::objects::JObject<'j>> {
    get_samples_with_accessor(env, samples, read_groups, "org/rugatk/bindings/ReadGroupAccess")
}

pub fn get_samples_with_accessor<'j>(
    env: &mut JNIEnv<'j>,
    samples: jni::objects::JObject<'j>,
    read_groups: jni::objects::JObject<'j>,
    accessor: &str,
) -> jni::errors::Result<jni::objects::JObject<'j>> {
    while env.call_method(&read_groups, "hasNext", "()Z", &[])?.z()? {
        env.with_local_frame(8, |env| -> jni::errors::Result<()> {
            // The typed adapter performs the original checkcast and virtual getSample call.
            let sample = env.call_static_method(
                accessor, "nextSample",
                "(Ljava/util/Iterator;)Ljava/lang/String;", &[(&read_groups).into()],
            )?.l()?;
            if !sample.is_null() {
                env.call_method(&samples, "add", "(Ljava/lang/Object;)Z", &[(&sample).into()])?;
            }
            Ok(())
        })?;
    }
    Ok(samples)
}

/// The two comparisons in getReadBaseQualityAtReferenceCoordinate are made
/// separately so that a coordinate before the start never calls read.getEnd().
pub fn coordinate_before(first: i32, second: i32) -> bool {
    first < second
}

/// A hit carries its read-consuming index. For an operator that does not
/// consume read bases the ABI selects first_read, using the original HTSJDK
/// call only after this half-open reference interval matched.
pub fn getReadIndexForReferenceCoordinate(
    first_read: i32, first_reference: i32, last_reference: i32, reference: i32,
) -> Option<i32> {
    (first_reference <= reference && reference < last_reference)
        .then(|| first_read.wrapping_add(reference.wrapping_sub(first_reference)))
}
