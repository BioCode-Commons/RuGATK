//! Read-threading projection of a clipping operation on a mapped assembly read.
#![allow(non_snake_case)]
use crate::{
    cigar_utils::{alignmentStartShift, clipCigar, revertSoftClips},
    locus_iterator_by_state::LocusRead,
    read_utils::getSoftStart,
    reference_types::{Failure, HtsResult},
};

pub(crate) fn applyHardClipBases(read: &mut LocusRead, start: i32, stop: i32) -> HtsResult<()> {
    let length = read.bases.len() as i32;
    if start < 0 || stop >= length || stop < start || start != 0 && stop != length - 1 {
        return Err(Failure(3, "Invalid tail clipping coordinates".into()));
    }
    let count = stop - start + 1;
    if count == length {
        read.bases.clear();
        read.quals.clear();
        read.cigar.clear();
        read.end = read.start - 1;
        return Ok(());
    }
    let cigar = clipCigar(&read.cigar, start, stop + 1, b'H')?;
    // System.arraycopy copies only retained qualities. In particular, HTSJDK
    // can represent missing qualities with a zero-length byte array.
    let from = if start == 0 { count } else { 0 };
    let sourceEnd = (from + (length - count)) as usize;
    if sourceEnd > read.quals.len() {
        return Err(Failure(
            3,
            format!(
                "java.lang.ArrayIndexOutOfBoundsException: arraycopy: last source index {sourceEnd} out of bounds for byte[{}]",
                read.quals.len()
            ),
        ));
    }
    if start == 0 {
        read.start += alignmentStartShift(&read.cigar, count);
    }
    read.bases.drain(start as usize..=stop as usize);
    read.quals.truncate(sourceEnd);
    if from > 0 {
        read.quals.drain(..from as usize);
    }
    read.cigar = cigar;
    updateEnd(read);
    Ok(())
}

pub(crate) fn applyRevertSoftClippedBases(read: &mut LocusRead) -> HtsResult<()> {
    if !read
        .cigar
        .first()
        .into_iter()
        .chain(read.cigar.last())
        .any(|el| matches!(el.operator, b'H' | b'S'))
    {
        return Ok(());
    }
    let newStart = getSoftStart(read.start, &read.cigar);
    read.cigar = revertSoftClips(&read.cigar)?;
    read.start = newStart.max(1);
    if newStart <= 0 {
        applyHardClipBases(read, 0, -newStart)?;
        read.start = 1;
    }
    updateEnd(read);
    Ok(())
}

fn updateEnd(read: &mut LocusRead) {
    read.end = read.start - 1
        + read
            .cigar
            .iter()
            .filter(|el| el.consumes_reference_bases)
            .map(|el| el.length)
            .sum::<i32>();
}

/// The soft-clip operation preserves read and quality arrays for overlapping
/// fragment correction. Only the alignment is changed.
pub(crate) fn applySoftClipBases(read: &mut LocusRead, start: i32, stop: i32) -> HtsResult<()> {
    let length = read.bases.len() as i32;
    if length <= 2 {
        return Ok(());
    }
    let myStop = stop.min(start + length - 2);
    if start > 0 && myStop != length - 1 {
        return Err(Failure(
            3,
            format!(
                "java.lang.IllegalStateException: Cannot apply soft clipping operator to the middle of a read: {} to be clipped at {start}-{myStop}",
                read.getName()
            ),
        ));
    }
    let cigar = clipCigar(&read.cigar, start, myStop + 1, b'S')?;
    if start == 0 {
        read.start += alignmentStartShift(&read.cigar, stop + 1);
    }
    read.cigar = cigar;
    updateEnd(read);
    Ok(())
}

/// Copy exactly the retained span. HTSJDK can supply a zero-length quality
/// array for a nonempty read. System.arraycopy preserves that exception.
fn copySpan<'j>(
    env: &mut jni::JNIEnv<'j>,
    source: &jni::objects::JObject,
    offset: i32,
    length: i32,
) -> HtsResult<jni::objects::JByteArray<'j>> {
    let target = env.new_byte_array(length)?;
    env.call_static_method(
        "java/lang/System",
        "arraycopy",
        "(Ljava/lang/Object;ILjava/lang/Object;II)V",
        &[
            source.into(),
            offset.into(),
            (&target).into(),
            0.into(),
            length.into(),
        ],
    )?;
    Ok(target)
}

/// PairHMM only consumes the bases, qualities, mapping information and read
/// group. Other tags on this temporary copy are cleared by ReadUtils.emptyRead.
pub(crate) fn applyPairHMMHardClip<'j>(
    adapter: &crate::pairhmm_input_score_imputator::PairHMMReadAdapter,
    read: &mut crate::sam_record_read::ReadData<'_, 'j>,
    cigar: &mut Vec<crate::cigar_utils::CigarElement>,
    start: i32,
    end: i32,
) -> HtsResult<jni::objects::JObject<'j>> {
    applyRecordHardClip(adapter, read, cigar, start, end, false)
}

pub(crate) fn applyRecordHardClip<'j>(
    adapter: &crate::pairhmm_input_score_imputator::PairHMMReadAdapter,
    read: &mut crate::sam_record_read::ReadData<'_, 'j>,
    cigar: &mut Vec<crate::cigar_utils::CigarElement>,
    start: i32,
    end: i32,
    clipAttributes: bool,
) -> HtsResult<jni::objects::JObject<'j>> {
    use crate::read_utils;
    use std::fmt::Write;
    let length = read.getLength()? as i32 - (end - start);
    if length == 0 {
        return read_utils::emptyRead(read);
    }
    let mapped = read.mapped()?;
    let next = if mapped {
        clipCigar(cigar, start, end, b'H')?
    } else {
        Vec::new()
    };
    let offset = if start == 0 { end } else { 0 };
    let bases = read
        .env
        .call_method(&read.obj, "getReadBases", "()[B", &[])?
        .l()?;
    let kept = copySpan(read.env, &bases, offset, length)?;
    let quals = read
        .env
        .call_method(&read.obj, "getBaseQualities", "()[B", &[])?
        .l()?;
    let kept_quals = copySpan(read.env, &quals, offset, length)?;
    let obj = read
        .env
        .call_method(&read.obj, "clone", "()Ljava/lang/Object;", &[])?
        .l()?;
    if clipAttributes {
        let originalLength = read.env.get_array_length(&jni::objects::JByteArray::from(bases))?;
        crate::sam_record_read::hardClipAttributes(read.env, &obj, offset, length, originalLength)?;
    }
    let mut copy = adapter.read(read.env, obj)?.0;
    copy.setBaseQualities(&kept_quals)?;
    copy.env
        .call_method(&copy.obj, "setReadBases", "([B)V", &[(&kept).into()])?;
    let mut text = String::new();
    for el in &next {
        write!(text, "{}{}", el.length, char::from(el.operator)).expect("String write");
    }
    let value = copy.env.new_string(text)?;
    copy.env.call_method(
        &copy.obj,
        "setCigarString",
        "(Ljava/lang/String;)V",
        &[(&value).into()],
    )?;
    let obj = copy.obj;
    if start == 0 && mapped {
        let contig = read.getContig()?;
        let pos = read
            .getStart()?
            .wrapping_add(alignmentStartShift(cigar, end));
        read.env.call_method(
            &obj,
            "setReferenceName",
            "(Ljava/lang/String;)V",
            &[(&contig).into()],
        )?;
        read.env
            .call_method(&obj, "setAlignmentStart", "(I)V", &[pos.into()])?;
        read.env
            .call_method(&obj, "setReadUnmappedFlag", "(Z)V", &[false.into()])?;
    }
    *cigar = next;
    if read.hasAttribute(Some(read_utils::BQSR_BASE_INSERTION_QUALITIES))?
        || read.hasAttribute(Some(read_utils::BQSR_BASE_DELETION_QUALITIES))?
    {
        let ins = read_utils::getBaseInsertionQualities(read)?;
        let ins = read.env.byte_array_from_slice(&ins)?;
        let ins = copySpan(read.env, &ins, offset, length)?;
        let del = read_utils::getBaseDeletionQualities(read)?;
        let del = read.env.byte_array_from_slice(&del)?;
        let del = copySpan(read.env, &del, offset, length)?;
        let ins = read.env.convert_byte_array(ins)?;
        let del = read.env.convert_byte_array(del)?;
        let mut copy = adapter.read(read.env, obj)?.0;
        read_utils::setInsertionBaseQualities(&mut copy, &ins)?;
        read_utils::setDeletionBaseQualities(&mut copy, &del)?;
        return Ok(copy.obj);
    }
    Ok(obj)
}

pub(crate) fn leadingHardClip(read: &LocusRead) -> i32 {
    read.cigar
        .first()
        .filter(|e| e.operator == b'H')
        .map_or(0, |e| e.length)
}

/// Materialize a nonempty clipped projection on a defensive HTSJDK copy.
/// Existing hard clips have already been removed from the original arrays.
pub(crate) fn copyClippedRecord(
    env: &mut jni::JNIEnv,
    methods: &crate::sam_record_read::Methods,
    original: &jni::objects::JObject,
    read: &LocusRead,
    originalLeadingHardClip: i32,
) -> HtsResult<jni::objects::GlobalRef> {
    use crate::{instance_method::invoke, read_utils, sam_record_read::ReadData};
    use std::fmt::Write;
    env.with_local_frame(48, |env| -> HtsResult<_> {
        let obj = invoke!(env, original, "clone", "()Ljava/lang/Object;", &[])?.l()?;
        let old = invoke!(env, original, "getReadLength", "()I", &[])?.i()?;
        let length = read.bases.len() as i32;
        let offset = leadingHardClip(read) - originalLeadingHardClip;
        if old != length {
            crate::sam_record_read::hardClipAttributes(env, &obj, offset, length, old)?;
            let rec = env.new_local_ref(original)?;
            let mut input = ReadData::new(env, methods, rec)?;
            if input.hasAttribute(Some(read_utils::BQSR_BASE_INSERTION_QUALITIES))?
                || input.hasAttribute(Some(read_utils::BQSR_BASE_DELETION_QUALITIES))?
            {
                let ins = read_utils::getBaseInsertionQualities(&mut input)?;
                let del = read_utils::getBaseDeletionQualities(&mut input)?;
                let mut clipped = |q: &[u8]| -> HtsResult<Vec<u8>> {
                    let a = env.byte_array_from_slice(q)?;
                    let span = copySpan(env, &a, offset, length)?;
                    Ok(env.convert_byte_array(span)?)
                };
                let ins = clipped(&ins)?;
                let del = clipped(&del)?;
                let rec = env.new_local_ref(&obj)?;
                let mut copy = ReadData::new(env, methods, rec)?;
                read_utils::setInsertionBaseQualities(&mut copy, &ins)?;
                read_utils::setDeletionBaseQualities(&mut copy, &del)?;
            }
            let bases = env.byte_array_from_slice(&read.bases)?;
            invoke!(env, &obj, "setReadBases", "([B)V", &[(&bases).into()])?;
        }
        let quals = env.byte_array_from_slice(&read.quals)?;
        invoke!(env, &obj, "setBaseQualities", "([B)V", &[(&quals).into()])?;
        let mut s = String::new();
        for e in &read.cigar {
            write!(s, "{}{}", e.length, char::from(e.operator)).unwrap();
        }
        let cigar = env.new_string(s)?;
        invoke!(
            env,
            &obj,
            "setCigarString",
            "(Ljava/lang/String;)V",
            &[(&cigar).into()],
        )?;
        invoke!(env, &obj, "setAlignmentStart", "(I)V", &[read.start.into()])?;
        Ok(env.new_global_ref(obj)?)
    })
}
