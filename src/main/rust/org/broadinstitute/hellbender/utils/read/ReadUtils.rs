//! ReadUtils.createCommonSAMWriter and CRAM version selection.
#![allow(non_snake_case)]
use crate::java_stack_trace::{AtJavaSite, Site};
use crate::{
    reference_types::{text, Failure, HtsResult},
    sam_file_gatk_read_writer::SAMFileGATKReadWriter,
};
use jni::{objects::JObject, JNIEnv};
pub(crate) fn getOriginalBaseQualities<'j>(
    read: &mut crate::sam_record_read::ReadData<'_, 'j>,
) -> HtsResult<Option<jni::objects::JByteArray<'j>>> {
    let original = read.original_quality_string()?;
    if original.is_null() || read.empty_quality_string(&original)? {
        return Ok(None);
    }
    let decoded = read.fastq_to_phred(&original).at_pending(
        read.env,
        Site::new(
            "org.broadinstitute.hellbender.utils.read.ReadUtils",
            "getOriginalBaseQualities",
            "ReadUtils.java",
            117,
        ),
    )?;
    Ok(Some(decoded))
}

pub(crate) fn getCRAMVersion<'j>(
    env: &mut JNIEnv<'j>,
    raw: Option<&str>,
) -> HtsResult<JObject<'j>> {
    let raw = raw.ok_or_else(|| {
        Failure(
            3,
            "java.lang.IllegalArgumentException: object cannot be null".into(),
        )
    })?;
    let key=match raw.trim_matches(|c| c<='\u{20}') {
        "3.0"=>"CRAM_v3", "3.1"=>"CRAM_v3_1",
        _=>return Err(Failure(2,format!("Bad input: Unsupported CRAM version '{raw}'. Supported values are '3.0' and '3.1'."))),
    };
    Ok(env
        .get_static_field(
            "htsjdk/samtools/cram/common/CramVersions",
            key,
            "Lhtsjdk/samtools/cram/common/CRAMVersion;",
        )?
        .l()?)
}
// Preserve the corresponding ReadUtils.createCommonSAMWriter argument order.
#[allow(clippy::too_many_arguments)]
pub(crate) fn createCommonSAMWriter<'j>(
    env: &mut JNIEnv<'j>,
    output: &JObject,
    reference: &JObject,
    header: &JObject,
    pre_sorted: bool,
    mut index: bool,
    md5: bool,
    version: &JObject,
) -> HtsResult<SAMFileGATKReadWriter> {
    let path = text(env, output, "toString")?;
    let order = env
        .call_method(
            header,
            "getSortOrder",
            "()Lhtsjdk/samtools/SAMFileHeader$SortOrder;",
            &[],
        )?
        .l()?;
    if index && text(env, &order, "name")? != "coordinate" {
        crate::logging_utils::log(env,"org.broadinstitute.hellbender.utils.read.ReadUtils","warn",&format!("Skipping index file creation for: {path}. Index file creation requires reads in coordinate sorted order."))?;
        index = false;
    }
    let f = env.new_object("htsjdk/samtools/SAMFileWriterFactory", "()V", &[])?;
    env.call_method(
        &f,
        "setCreateIndex",
        "(Z)Lhtsjdk/samtools/SAMFileWriterFactory;",
        &[index.into()],
    )?;
    env.call_method(
        &f,
        "setCreateMd5File",
        "(Z)Lhtsjdk/samtools/SAMFileWriterFactory;",
        &[md5.into()],
    )?;
    if !version.is_null() && path.ends_with(".cram") {
        let s = env.new_object(
            "htsjdk/samtools/cram/structure/CRAMEncodingStrategy",
            "()V",
            &[],
        )?;
        env.call_method(&s,"setCramVersion","(Lhtsjdk/samtools/cram/common/CRAMVersion;)Lhtsjdk/samtools/cram/structure/CRAMEncodingStrategy;",&[version.into()])?;
        env.call_method(&f,"setCRAMEncodingStrategy","(Lhtsjdk/samtools/cram/structure/CRAMEncodingStrategy;)Lhtsjdk/samtools/SAMFileWriterFactory;",&[(&s).into()])?;
    }
    createCommonSAMWriterFromFactory(env, &f, output, reference, header, pre_sorted).at_pending(
        env,
        Site::new(
            "org.broadinstitute.hellbender.utils.read.ReadUtils",
            "createCommonSAMWriter",
            "ReadUtils.java",
            990,
        ),
    )
}

/// Path overload of ReadUtils.createCommonSAMWriterFromFactory.
fn createCommonSAMWriterFromFactory<'j>(
    env: &mut JNIEnv<'j>,
    f: &JObject,
    output: &JObject,
    reference: &JObject,
    header: &JObject,
    pre_sorted: bool,
) -> HtsResult<SAMFileGATKReadWriter> {
    if reference.is_null() && text(env, output, "toString")?.ends_with(".cram") {
        return Err(Failure(
            2,
            "A reference file is required for writing CRAM files".into(),
        ));
    }
    let call = Site::new(
        "org.broadinstitute.hellbender.utils.read.ReadUtils",
        "createCommonSAMWriterFromFactory",
        "ReadUtils.java",
        1057,
    );
    let copy = env
        .call_method(header, "clone", "()Lhtsjdk/samtools/SAMFileHeader;", &[])
        .at_pending(env, call)?
        .l()?;
    let writer=env.call_method(f,"makeWriter","(Lhtsjdk/samtools/SAMFileHeader;ZLjava/nio/file/Path;Ljava/nio/file/Path;)Lhtsjdk/samtools/SAMFileWriter;",&[(&copy).into(),pre_sorted.into(),output.into(),reference.into()]).at_pending(env,call)?.l()?;
    let header = env
        .call_method(
            &writer,
            "getFileHeader",
            "()Lhtsjdk/samtools/SAMFileHeader;",
            &[],
        )?
        .l()?;
    SAMFileGATKReadWriter::new(env, writer, header)
}

pub(crate) fn assertAttributeNameIsLegal(
    env: &mut JNIEnv,
    attribute_name: Option<&str>,
) -> HtsResult<()> {
    let name = attribute_name.unwrap_or_default();
    // For the ASCII subset, these predicates give the same result as
    // Character.isLetter and Character.isLetterOrDigit without JNI calls.
    let valid = match name.as_bytes() {
        [first, second] if first.is_ascii() && second.is_ascii() => {
            first.is_ascii_alphabetic() && second.is_ascii_alphanumeric()
        }
        _ => {
            let mut units = name.encode_utf16();
            match (units.next(), units.next(), units.next()) {
                (Some(first), Some(second), None) => {
                    env.call_static_method(
                        "java/lang/Character",
                        "isLetter",
                        "(C)Z",
                        &[jni::objects::JValue::Char(first)],
                    )?
                    .z()?
                        && env.call_static_method(
                            "java/lang/Character",
                            "isLetterOrDigit",
                            "(C)Z",
                            &[jni::objects::JValue::Char(second)],
                        )?
                        .z()?
                }
                _ => false,
            }
        }
    };
    if valid {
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

pub(crate) fn getSAMReadGroupRecord<'j>(
    read: &mut crate::sam_record_read::ReadData<'_, 'j>,
    header: &JObject,
) -> HtsResult<JObject<'j>> {
    read.getSAMReadGroupRecord(header)
}
