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

/// ReadUtils.getSamplesFromHeader for the direct HTSJDK runtime. Preserve
/// java.lang.String ordering and exclude read groups without a sample.
#[cfg(feature = "htsjdk-jni")]
#[allow(non_snake_case)]
pub(crate) fn sampleNamesFromHeader(
    env: &mut jni::JNIEnv,
    header: &jni::objects::JObject,
) -> crate::reference_types::HtsResult<Vec<String>> {
    let samples = sampleSetFromHeader(env, header)?;
    let samples = env.auto_local(samples);
    sampleNamesFromSet(env, &samples)
}

#[cfg(feature = "htsjdk-jni")]
#[allow(non_snake_case)]
pub(crate) fn sampleSetFromHeader<'j>(
    env: &mut jni::JNIEnv<'j>,
    header: &jni::objects::JObject,
) -> crate::reference_types::HtsResult<jni::objects::JObject<'j>> {
    let groups = env
        .call_method(header, "getReadGroups", "()Ljava/util/List;", &[])?
        .l()?;
    let iterator = env
        .call_method(groups, "iterator", "()Ljava/util/Iterator;", &[])?
        .l()?;
    let samples = env.new_object("java/util/TreeSet", "()V", &[])?;
    while env.call_method(&iterator, "hasNext", "()Z", &[])?.z()? {
        env.with_local_frame(8, |env| -> jni::errors::Result<()> {
            let group = env
                .call_method(&iterator, "next", "()Ljava/lang/Object;", &[])?
                .l()?;
            let sample = env
                .call_method(group, "getSample", "()Ljava/lang/String;", &[])?
                .l()?;
            if !sample.is_null() {
                env.call_method(
                    &samples,
                    "add",
                    "(Ljava/lang/Object;)Z",
                    &[(&sample).into()],
                )?;
            }
            Ok(())
        })?;
    }
    Ok(samples)
}

#[cfg(feature = "htsjdk-jni")]
#[allow(non_snake_case)]
pub(crate) fn sampleNamesFromSet(
    env: &mut jni::JNIEnv,
    samples: &jni::objects::JObject,
) -> crate::reference_types::HtsResult<Vec<String>> {
    let names = env
        .call_static_method(
            "java/util/List",
            "copyOf",
            "(Ljava/util/Collection;)Ljava/util/List;",
            &[samples.into()],
        )?
        .l()?;
    crate::command_line_program::strings(env, &names)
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

pub const CANNOT_COMPUTE_ADAPTOR_BOUNDARY: i32 = i32::MIN;
const DEFAULT_ADAPTOR_SIZE: i32 = 100;

pub(crate) fn hasWellDefinedFragmentSize(
    read: &mut crate::sam_record_read::ReadData,
    fragmentLength: i32,
) -> HtsResult<Option<i32>> {
    if fragmentLength == 0 || read.flags() & 1 == 0 || !read.mapped()? || read.mateIsUnmapped()? {
        return Ok(None);
    }
    let reverse = read.flags() & 16 != 0;
    if reverse == (read.flags() & 32 != 0) {
        return Ok(None);
    }
    let mateStart =
        crate::instance_method::invoke!(read.env, &read.obj, "getMateAlignmentStart", "()I", &[])?
            .i()?;
    let well_defined = if reverse {
        read.getEnd()? > mateStart
    } else {
        read.getStart()? <= mateStart.wrapping_add(fragmentLength)
    };
    Ok(well_defined.then_some(mateStart))
}

pub(crate) fn getAdaptorBoundary(
    read: &mut crate::sam_record_read::ReadData,
    fragmentLength: i32,
) -> HtsResult<i32> {
    let Some(mate) = hasWellDefinedFragmentSize(read, fragmentLength)? else {
        return Ok(CANNOT_COMPUTE_ADAPTOR_BOUNDARY);
    };
    if read.flags() & 16 != 0 {
        Ok(mate.wrapping_sub(1))
    } else {
        Ok(read.getStart()?.wrapping_add(fragmentLength.wrapping_abs()))
    }
}

pub fn isBaseInsideAdaptor(
    adaptorBoundary: i32,
    fragmentLength: i32,
    reverse: bool,
    basePos: i64,
) -> bool {
    if adaptorBoundary == CANNOT_COMPUTE_ADAPTOR_BOUNDARY || fragmentLength > DEFAULT_ADAPTOR_SIZE {
        return false;
    }
    if reverse {
        basePos <= i64::from(adaptorBoundary)
    } else {
        basePos >= i64::from(adaptorBoundary)
    }
}

/// Resolve the assigned contig even on an unmapped read with a placed mate.
pub fn getAssignedReferenceIndex(env: &mut JNIEnv, read: &JObject, header: &JObject) -> HtsResult<i32> {
    use crate::instance_method::invoke;
    let name = invoke!(env,read,"getReferenceName","()Ljava/lang/String;",&[])?.l()?;
    let name = env.auto_local(name);
    Ok(invoke!(env,header,"getSequenceIndex","(Ljava/lang/String;)I",&[(&*name).into()])?.i()?)
}

pub fn readHasNoAssignedPosition(env: &mut JNIEnv, read: &JObject) -> HtsResult<bool> {
    use crate::{instance_method::invoke, read_constants::{UNSET_CONTIG, UNSET_POSITION}};
    let contig = invoke!(env,read,"getReferenceName","()Ljava/lang/String;",&[])?.l()?;
    let contig = env.auto_local(jni::objects::JString::from(contig));
    Ok(contig.is_null()
        || env.get_string(&contig)?.to_bytes() == UNSET_CONTIG.as_bytes()
        || invoke!(env,read,"getAlignmentStart","()I",&[])?.i()? == UNSET_POSITION)
}

/// Normalize only the flags exposed by GATKRead. A read with no assigned
/// coordinates counts as unmapped even if its SAM unmapped bit is unset.
pub(crate) fn getSAMFlagsForRead(read: &mut crate::sam_record_read::ReadData) -> HtsResult<i32> {
    let flags = read.flags();
    let mut result = flags & 0x0f00; // secondary, vendor QC, duplicate, supplementary
    if flags & 0x1 != 0 {
        result |= flags & 0xc3; // paired, properly paired, first, second
        result |= if read.mateIsUnmapped()? { 0x8 } else { flags & 0x20 };
    }
    result |= if read.mapped()? { flags & 0x10 } else { 0x4 };
    Ok(result)
}

pub(crate) fn getMateReferenceIndex(
    read: &mut crate::sam_record_read::ReadData,
    header: &JObject,
) -> HtsResult<i32> {
    use crate::instance_method::invoke;
    if read.mateIsUnmapped()? {
        return Ok(-1);
    }
    let name = read.mappedMateContig()?;
    Ok(invoke!(read.env, header, "getSequenceIndex", "(Ljava/lang/String;)I", &[(&name).into()])?.i()?)
}

use crate::cigar_utils::CigarElement;

pub fn getSoftStart(start: i32, cigar: &[CigarElement]) -> i32 {
    let mut soft = start;
    for e in cigar {
        match e.operator {
            b'S' => soft = soft.wrapping_sub(e.length),
            b'H' => (),
            _ => break,
        }
    }
    soft
}

/// Soft clips consume reference span in this coordinate system. For a deletion
/// or skipped region the offset is the first read index of that element.
pub fn getReadIndexForReferenceCoordinateInCigar(
    alignmentStart: i32, cigar: &[CigarElement], refCoord: i32,
) -> Option<(i32, &CigarElement)> {
    let mut first = alignmentStart;
    if refCoord < first {
        return None;
    }
    let mut offset = 0i32;
    for e in cigar {
        if e.consumes_reference_bases || e.operator == b'S' {
            let end = first.wrapping_add(e.length);
            if let Some(index) = getReadIndexForReferenceCoordinate(offset, first, end, refCoord) {
                return Some((if e.consumes_read_bases { index } else { offset }, e));
            }
            first = end;
        }
        if e.consumes_read_bases {
            offset = offset.wrapping_add(e.length);
        }
    }
    None
}

pub const READ_INDEX_NOT_FOUND: i32 = -1;

/// Deletions and skipped spans have a CIGAR offset but no read base.
pub fn getReadBaseAtReferenceCoordinate(
    start: i32,
    end: i32,
    cigar: &[CigarElement],
    refCoord: i32,
    getBase: impl FnOnce(i32) -> HtsResult<u8>,
) -> HtsResult<Option<u8>> {
    if refCoord < start || end < refCoord {
        return Ok(None);
    }
    match getReadIndexForReferenceCoordinateInCigar(getSoftStart(start, cigar), cigar, refCoord) {
        Some((i, op)) if i != READ_INDEX_NOT_FOUND && op.consumes_read_bases => getBase(i).map(Some),
        _ => Ok(None),
    }
}

pub fn getReadBaseQualityAtReferenceCoordinate(
    start: i32, end: i32, cigar: &[CigarElement], qualities: &[i8], refCoord: i32,
) -> HtsResult<Option<i8>> {
    if refCoord < start || end < refCoord {
        return Ok(None);
    }
    let offset = getReadIndexForReferenceCoordinateInCigar(getSoftStart(start, cigar), cigar, refCoord);
    match offset {
        Some((index, op)) if op.consumes_read_bases => {
            let quality = qualities.get(index as usize).ok_or_else(|| Failure(3, format!(
                "java.lang.ArrayIndexOutOfBoundsException: Index {index} out of bounds for length {}",
                qualities.len()
            )))?;
            Ok(Some(*quality))
        }
        _ => Ok(None),
    }
}

pub fn isF2R1(isReverseStrand: bool, isFirstOfPair: bool) -> bool {
    isReverseStrand == isFirstOfPair
}

pub const DEFAULT_INSERTION_DELETION_QUAL: u8 = 45;
pub const BQSR_BASE_INSERTION_QUALITIES: &str = "BI";
pub const BQSR_BASE_DELETION_QUALITIES: &str = "BD";

fn existing_indel_qualities(
    read: &mut crate::sam_record_read::ReadData<'_, '_>,
    tag: &str,
    method: &'static str,
    line: i32,
) -> HtsResult<Option<Vec<u8>>> {
    let encoded = read.attribute_as_java_string(tag)?;
    let decoded = read.fastq_to_phred(&encoded).at_pending(
        read.env,
        Site::new(
            "org.broadinstitute.hellbender.utils.read.ReadUtils",
            method,
            "ReadUtils.java",
            line,
        ),
    )?;
    if decoded.is_null() {
        Ok(None)
    } else {
        Ok(Some(read.env.convert_byte_array(decoded)?))
    }
}

pub(crate) fn getExistingBaseInsertionQualities(
    read: &mut crate::sam_record_read::ReadData<'_, '_>,
) -> HtsResult<Option<Vec<u8>>> {
    existing_indel_qualities(
        read,
        BQSR_BASE_INSERTION_QUALITIES,
        "getExistingBaseInsertionQualities",
        825,
    )
}

pub(crate) fn getBaseInsertionQualities(
    read: &mut crate::sam_record_read::ReadData<'_, '_>,
) -> HtsResult<Vec<u8>> {
    match getExistingBaseInsertionQualities(read)? {
        Some(qualities) => Ok(qualities),
        None => Ok(vec![
            DEFAULT_INSERTION_DELETION_QUAL;
            read.getBaseQualityCount()?
        ]),
    }
}

pub(crate) fn getExistingBaseDeletionQualities(
    read: &mut crate::sam_record_read::ReadData<'_, '_>,
) -> HtsResult<Option<Vec<u8>>> {
    existing_indel_qualities(
        read,
        BQSR_BASE_DELETION_QUALITIES,
        "getExistingBaseDeletionQualities",
        832,
    )
}

pub(crate) fn getBaseDeletionQualities(
    read: &mut crate::sam_record_read::ReadData<'_, '_>,
) -> HtsResult<Vec<u8>> {
    match getExistingBaseDeletionQualities(read)? {
        Some(qualities) => Ok(qualities),
        None => Ok(vec![
            DEFAULT_INSERTION_DELETION_QUAL;
            read.getBaseQualityCount()?
        ]),
    }
}

/// Trailing soft clips count only if some non-clipping operator precedes them.
pub fn getSoftEnd(end: i32, cigar: &[CigarElement]) -> i32 {
    let mut soft = end;
    for e in cigar.iter().rev() {
        match e.operator {
            b'S' => soft = soft.wrapping_add(e.length),
            b'H' => (),
            _ => return soft,
        }
    }
    end
}

/// Copy the underlying record, preserving its header, placement and read group.
pub(crate) fn emptyRead<'j>(
    read: &mut crate::sam_record_read::ReadData<'_, 'j>,
) -> HtsResult<JObject<'j>> {
    use jni::objects::JValue;
    let env = &mut *read.env;
    let copy = env
        .call_method(&read.obj, "clone", "()Ljava/lang/Object;", &[])?
        .l()?;
    env.call_method(&copy, "setReadUnmappedFlag", "(Z)V", &[JValue::Bool(1)])?;
    env.call_method(&copy, "setMappingQuality", "(I)V", &[JValue::Int(0)])?;
    let blank = env.new_string("")?;
    env.call_method(
        &copy,
        "setCigarString",
        "(Ljava/lang/String;)V",
        &[JValue::Object(&blank)],
    )?;
    for setter in ["setReadBases", "setBaseQualities"] {
        let empty = env.new_byte_array(0)?;
        env.call_method(&copy, setter, "([B)V", &[JValue::Object(&empty)])?;
    }
    env.call_method(&copy, "clearAttributes", "()V", &[])?;
    let group = env
        .call_method(
            &read.obj,
            "getAttribute",
            "(S)Ljava/lang/Object;",
            &[JValue::Short(i16::from_le_bytes(*b"RG"))],
        )?
        .l()?;
    if !group.is_null() {
        if !env.is_instance_of(&group, "java/lang/String")? {
            return Err(Failure(3, "non-string RG tag".into()));
        }
        let key = env.new_string("RG")?;
        env.call_method(
            &copy,
            "setAttribute",
            "(Ljava/lang/String;Ljava/lang/Object;)V",
            &[JValue::Object(&key), JValue::Object(&group)],
        )?;
    }
    Ok(copy)
}

fn set_indel_qualities(
    read: &mut crate::sam_record_read::ReadData<'_, '_>,
    tag: &str,
    values: &[u8],
) -> HtsResult<()> {
    let array = read.env.byte_array_from_slice(values)?;
    let encoded = read
        .env
        .call_static_method(
            "htsjdk/samtools/SAMUtils",
            "phredToFastq",
            "([B)Ljava/lang/String;",
            &[jni::objects::JValue::Object(&array)],
        )?
        .l()?;
    read.setStringAttribute(tag, &encoded)
}

pub(crate) fn setInsertionBaseQualities(
    read: &mut crate::sam_record_read::ReadData<'_, '_>,
    values: &[u8],
) -> HtsResult<()> {
    set_indel_qualities(read, BQSR_BASE_INSERTION_QUALITIES, values)
}

pub(crate) fn setDeletionBaseQualities(
    read: &mut crate::sam_record_read::ReadData<'_, '_>,
    values: &[u8],
) -> HtsResult<()> {
    set_indel_qualities(read, BQSR_BASE_DELETION_QUALITIES, values)
}

/// Resolve RG against the supplied header, not the header attached to the SAMRecord.
pub fn getPlatform<'j>(
    env: &mut JNIEnv<'j>,
    read: &JObject,
    header: &JObject,
) -> HtsResult<JObject<'j>> {
    env.with_local_frame_returning_local(8, |env| {
        let tag = i16::from_le_bytes(*b"RG");
        let rg = env.call_method(read, "getAttribute", "(S)Ljava/lang/Object;", &[tag.into()])?.l()?;
        if rg.is_null() {
            return Ok(JObject::null());
        }
        let string = env.find_class("java/lang/String")?;
        let id = env.call_method(&string, "cast", "(Ljava/lang/Object;)Ljava/lang/Object;", &[(&rg).into()])?.l()?;
        let group = env.call_method(header, "getReadGroup",
            "(Ljava/lang/String;)Lhtsjdk/samtools/SAMReadGroupRecord;", &[(&id).into()])?.l()?;
        if group.is_null() {
            return Ok(JObject::null());
        }
        Ok(env.call_method(&group, "getPlatform", "()Ljava/lang/String;", &[])?.l()?)
    })
}
