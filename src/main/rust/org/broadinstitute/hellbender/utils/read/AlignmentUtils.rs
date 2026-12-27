//! Corresponds to the alignment projection in GATK 4.7.0.0 AlignmentUtils.
#![allow(non_snake_case)]

use crate::cigar_utils::{countRefBasesAndSoftClips, CigarElement};
use std::borrow::Cow;
use std::fmt;

pub const GAP_CHARACTER: u8 = b'-';
pub type AlignedBases<'a> = (Cow<'a, [u8]>, Cow<'a, [u8]>);

#[derive(Debug, Eq, PartialEq)]
pub enum AlignmentError {
    IllegalArgument(String),
    NegativeArraySize(i32),
    ArrayIndexOutOfBounds(String),
    OutOfMemory,
}

impl fmt::Display for AlignmentError {
    fn fmt(&self, f: &mut fmt::Formatter<'_>) -> fmt::Result {
        match self {
            Self::IllegalArgument(message) | Self::ArrayIndexOutOfBounds(message) => {
                f.write_str(message)
            }
            Self::NegativeArraySize(size) => write!(f, "{size}"),
            Self::OutOfMemory => f.write_str("Java heap space"),
        }
    }
}

impl std::error::Error for AlignmentError {}

pub fn getBasesAndBaseQualitiesAlignedOneToOne<'a>(
    bases: &'a [u8],
    base_qualities: &'a [u8],
    cigar: &[CigarElement],
) -> Result<AlignedBases<'a>, AlignmentError> {
    getBasesAndBaseQualitiesAlignedOneToOneWithPadding(
        bases,
        base_qualities,
        cigar,
        GAP_CHARACTER,
        0,
    )
}

/// Corresponds to the overload accepting basePadCharacter and qualityPadCharacter.
pub fn getBasesAndBaseQualitiesAlignedOneToOneWithPadding<'a>(
    bases: &'a [u8],
    base_qualities: &'a [u8],
    cigar: &[CigarElement],
    base_pad_character: u8,
    quality_pad_character: u8,
) -> Result<AlignedBases<'a>, AlignmentError> {
    if !cigar
        .iter()
        .any(|element| matches!(element.operator, b'I' | b'D'))
    {
        return Ok((Cow::Borrowed(bases), Cow::Borrowed(base_qualities)));
    }
    let size = countRefBasesAndSoftClips(cigar, 0, cigar.len() as i32)?;
    if size < 0 {
        return Err(AlignmentError::NegativeArraySize(size));
    }
    let mut padded_bases = zeroed_array(size as usize)?;
    let mut padded_qualities = zeroed_array(size as usize)?;
    let mut literal_pos: i32 = 0;
    let mut padded_pos: i32 = 0;
    for element in cigar {
        let length = element.length;
        if element.consumes_read_bases {
            if element.consumes_reference_bases {
                arraycopy(bases, literal_pos, &mut padded_bases, padded_pos, length)?;
                arraycopy(
                    base_qualities,
                    literal_pos,
                    &mut padded_qualities,
                    padded_pos,
                    length,
                )?;
                padded_pos = padded_pos.wrapping_add(length);
            }
            literal_pos = literal_pos.wrapping_add(length);
        } else if element.consumes_reference_bases {
            for _ in 0..length {
                let index = padded_pos as usize;
                if index >= padded_bases.len() {
                    return Err(AlignmentError::ArrayIndexOutOfBounds(format!(
                        "Index {padded_pos} out of bounds for length {size}"
                    )));
                }
                padded_bases[index] = base_pad_character;
                padded_qualities[index] = quality_pad_character;
                padded_pos = padded_pos.wrapping_add(1);
            }
        }
    }
    Ok((Cow::Owned(padded_bases), Cow::Owned(padded_qualities)))
}

fn zeroed_array(size: usize) -> Result<Vec<u8>, AlignmentError> {
    let mut bytes = Vec::new();
    bytes
        .try_reserve_exact(size)
        .map_err(|_| AlignmentError::OutOfMemory)?;
    bytes.resize(size, 0);
    Ok(bytes)
}

fn arraycopy(
    source: &[u8],
    src: i32,
    destination: &mut [u8],
    dst: i32,
    length: i32,
) -> Result<(), AlignmentError> {
    let source_end = i64::from(src) + i64::from(length);
    let dest_end = i64::from(dst) + i64::from(length);
    let error = if src < 0 {
        Some(format!(
            "source index {src} out of bounds for byte[{}]",
            source.len()
        ))
    } else if dst < 0 {
        Some(format!(
            "destination index {dst} out of bounds for byte[{}]",
            destination.len()
        ))
    } else if length < 0 {
        Some(format!("length {length} is negative"))
    } else if source_end > source.len() as i64 {
        Some(format!(
            "last source index {source_end} out of bounds for byte[{}]",
            source.len()
        ))
    } else if dest_end > destination.len() as i64 {
        Some(format!(
            "last destination index {dest_end} out of bounds for byte[{}]",
            destination.len()
        ))
    } else {
        None
    };
    if let Some(message) = error {
        return Err(AlignmentError::ArrayIndexOutOfBounds(format!(
            "arraycopy: {message}"
        )));
    }
    destination[dst as usize..dest_end as usize]
        .copy_from_slice(&source[src as usize..source_end as usize]);
    Ok(())
}

/// Shifts half-open allele ranges in place, matching AlignmentUtils.normalizeAlleles.
pub fn normalizeAlleles(
    sequences: &[Vec<u8>],
    bounds: &mut [std::ops::Range<i32>],
    maxShift: i32,
    trim: bool,
) -> Result<(i32, i32), AlignmentError> {
    normalizeSlices(sequences, bounds, maxShift, trim)
}
pub(crate) fn normalizeSlices(
    sequences: &[impl AsRef<[u8]>],
    bounds: &mut [std::ops::Range<i32>],
    maxShift: i32,
    trim: bool,
) -> Result<(i32, i32), AlignmentError> {
    if sequences.is_empty() {
        return Err(AlignmentError::IllegalArgument(
            "The collection is empty: collection must not be null or empty.".into(),
        ));
    }
    if sequences.len() != bounds.len() {
        return Err(AlignmentError::IllegalArgument(
            "Must have one initial allele range per sequence".into(),
        ));
    }
    if bounds.iter().any(|r| r.start < maxShift) {
        return Err(AlignmentError::IllegalArgument(
            "maxShift goes past the start of a sequence".into(),
        ));
    }
    fn same_base(
        sequences: &[impl AsRef<[u8]>],
        bounds: &[std::ops::Range<i32>],
        position: impl Fn(&std::ops::Range<i32>) -> i32,
    ) -> Result<bool, AlignmentError> {
        let mut first = None;
        for (sequence, bound) in sequences.iter().zip(bounds) {
            let sequence = sequence.as_ref();
            let index = position(bound);
            let base = sequence.get(index as usize).ok_or_else(|| {
                AlignmentError::ArrayIndexOutOfBounds(format!(
                    "Index {index} out of bounds for length {}",
                    sequence.len()
                ))
            })?;
            if first.is_some_and(|b| b != *base) {
                return Ok(false);
            }
            first = Some(*base);
        }
        Ok(true)
    }
    let mut startShift = 0;
    let mut endShift = 0;
    let mut minSize = bounds.iter().map(|r| r.end - r.start).min().unwrap_or(0);
    while trim && minSize > 0 && same_base(sequences, bounds, |b| b.end - 1)? {
        for bound in &mut *bounds {
            bound.end -= 1;
        }
        minSize -= 1;
        endShift += 1;
    }
    while trim && minSize > 0 && same_base(sequences, bounds, |b| b.start)? {
        for bound in &mut *bounds {
            bound.start += 1;
        }
        minSize -= 1;
        startShift -= 1;
    }
    while startShift < maxShift
        && same_base(sequences, bounds, |b| b.start - 1)?
        && same_base(sequences, bounds, |b| b.end - 1)?
    {
        for bound in &mut *bounds {
            bound.start -= 1;
            bound.end -= 1;
        }
        startShift += 1;
        endShift += 1;
    }
    Ok((startShift, endShift))
}

/// Count strictly higher-quality soft-clipped bases in read coordinates.
pub fn countHighQualitySoftClips<R: crate::pileup_element::PileupReadQualities + ?Sized>(
    read: &R,
    qualThreshold: i8,
) -> Result<i32, AlignmentError> {
    if qualThreshold < 0 {
        return Err(AlignmentError::IllegalArgument(
            "Expected qualThreshold to be positive".into(),
        ));
    }
    let bounds = |e: crate::pileup_element::CigarIndexError| {
        AlignmentError::ArrayIndexOutOfBounds(e.to_string())
    };
    let mut count = 0;
    let mut pos = 0i32;
    for i in 0..read.numCigarElements() {
        let elem = read.getCigarElement(i).map_err(bounds)?;
        if elem.operator == b'S' {
            for _ in 0..elem.length {
                if read.getBaseQuality(pos).map_err(bounds)? > qualThreshold {
                    count += 1;
                }
                pos = pos.wrapping_add(1);
            }
        } else if elem.consumes_read_bases {
            pos = pos.wrapping_add(elem.length);
        }
    }
    Ok(count)
}

#[cfg(all(feature = "htsjdk-jni", feature = "jdk-math"))]
pub(crate) fn unclippedReadLength(read: &mut crate::sam_record_read::ReadData) -> HtsResult<i32> {
    use crate::instance_method::invoke;
    let cigar = read.getCigar()?;
    let count = invoke!(read.env, &cigar, "numCigarElements", "()I", &[])?.i()?;
    let mut softClippedBases = 0i32;
    for i in 0..count {
        let e = invoke!(
            read.env,
            &cigar,
            "getCigarElement",
            "(I)Lhtsjdk/samtools/CigarElement;",
            &[i.into()]
        )?
        .l()?;
        let op = invoke!(
            read.env,
            &e,
            "getOperator",
            "()Lhtsjdk/samtools/CigarOperator;",
            &[]
        )?
        .l()?;
        if invoke!(read.env, &op, "isClipping", "()Z", &[])?.z()?
            && invoke!(read.env, &op, "consumesReadBases", "()Z", &[])?.z()?
        {
            softClippedBases =
                softClippedBases.wrapping_add(invoke!(read.env, &e, "getLength", "()I", &[])?.i()?);
        }
        read.env.delete_local_ref(op)?;
        read.env.delete_local_ref(e)?;
    }
    Ok((read.getLength()? as i32).wrapping_sub(softClippedBases))
}

pub fn getNumHardClippedBases(cigar: &[CigarElement]) -> i32 {
    cigar
        .iter()
        .filter(|e| e.operator == b'H')
        .fold(0i32, |n, e| n.wrapping_add(e.length))
}

#[cfg(any(feature = "htsjdk-jni", feature = "jvm-free"))]
pub use crate::cigar_builder::CigarBuilderResult;
#[cfg(any(feature = "htsjdk-jni", feature = "jvm-free"))]
use crate::failure::{Failure, HtsResult};
#[cfg(any(feature = "htsjdk-jni", feature = "jvm-free"))]
fn invalid(message: &str) -> Failure {
    Failure(3, format!("java.lang.IllegalArgumentException: {message}"))
}

/// Project an inclusive reference span onto a haplotype. An endpoint in
/// a deletion has no matching base. Internal insertions remain in the slice.
#[cfg(any(feature = "htsjdk-jni", feature = "jvm-free"))]
pub fn getBasesCoveringRefInterval<'a>(
    refStart: i32,
    refEnd: i32,
    bases: &'a [u8],
    basesStartOnRef: i32,
    cigar: &[CigarElement],
) -> HtsResult<Option<&'a [u8]>> {
    if refStart < 0 || refEnd < refStart {
        return Err(invalid(&format!(
            "Bad start {refStart} and/or stop {refEnd}"
        )));
    }
    if basesStartOnRef < 0 {
        return Err(invalid(&format!(
            "BasesStartOnRef must be >= 0 but got {basesStartOnRef}"
        )));
    }
    let description = || {
        cigar
            .iter()
            .map(|el| format!("{}{}", el.length, char::from(el.operator)))
            .collect::<String>()
    };
    let length = cigar
        .iter()
        .filter(|el| el.consumes_read_bases)
        .fold(0i32, |n, el| n.wrapping_add(el.length));
    if bases.len() != length as usize {
        return Err(invalid(&format!(
            "Mismatch in length between reference bases {} and cigar length {}",
            bases.len(),
            description()
        )));
    }
    let mut pos = basesStartOnRef;
    let mut offset = 0i32;
    let mut first = -1;
    let mut last = -1;
    for el in cigar {
        let end = pos.wrapping_add(el.length);
        match el.operator {
            b'I' => offset = offset.wrapping_add(el.length),
            b'M' | b'X' | b'=' => {
                if (pos..end).contains(&refStart) {
                    first = offset + (refStart - pos);
                }
                if (pos..end).contains(&refEnd) {
                    last = offset + (refEnd - pos);
                    break;
                }
                offset = offset.wrapping_add(el.length);
                pos = end;
            }
            b'D' => {
                if (pos..end).contains(&refStart) || (pos..end).contains(&refEnd) {
                    return Ok(None);
                }
                pos = end;
            }
            op => {
                return Err(Failure(
                    3,
                    format!(
                        "java.lang.IllegalStateException: Unsupported operator {}{}",
                        el.length,
                        char::from(op)
                    ),
                ))
            }
        }
    }
    if first < 0 || last < 0 {
        return Err(Failure(3,format!("java.lang.IllegalStateException: Never found start {first} or stop {last} given cigar {}",description())));
    }
    Ok(Some(&bases[first as usize..=last as usize]))
}

#[cfg(any(feature = "htsjdk-jni", feature = "jvm-free"))]
pub fn trimCigarByReference(
    cigar: &[CigarElement],
    start: i32,
    end: i32,
) -> HtsResult<CigarBuilderResult> {
    trimCigar(cigar, start, end, true)
}

#[cfg(any(feature = "htsjdk-jni", feature = "jvm-free"))]
pub fn trimCigarByBases(
    cigar: &[CigarElement],
    start: i32,
    end: i32,
) -> HtsResult<CigarBuilderResult> {
    trimCigar(cigar, start, end, false)
}

#[cfg(any(feature = "htsjdk-jni", feature = "jvm-free"))]
fn trimCigar(
    cigar: &[CigarElement],
    start: i32,
    end: i32,
    byReference: bool,
) -> HtsResult<CigarBuilderResult> {
    use crate::cigar_builder::CigarBuilder;
    if start < 0 {
        return Err(invalid("start position can't be negative"));
    }
    if end < start {
        return Err(invalid(&format!("end {end} is before start {start}")));
    }
    let mut builder = CigarBuilder::default();
    let mut elementEnd = 0i32;
    let stop = end.wrapping_add(1);
    for &el in cigar {
        let elementStart = elementEnd;
        let consumes = if byReference {
            el.consumes_reference_bases
        } else {
            el.consumes_read_bases
        };
        if consumes {
            elementEnd = elementStart.wrapping_add(el.length);
        }
        // Keep zero-width elements on both boundaries.
        if elementEnd < start || (elementEnd == start && elementStart < start) {
            continue;
        }
        if elementStart > end && elementEnd > stop {
            break;
        }
        let length = if elementEnd == elementStart {
            el.length
        } else {
            stop.min(elementEnd) - start.max(elementStart)
        };
        builder.add(CigarElement { length, ..el })?;
    }
    if elementEnd <= end {
        return Err(invalid(&format!(
            "cigar elements don't reach end position (inclusive) {end}"
        )));
    }
    builder.makeAndRecordDeletionsRemovedResult()
}

#[cfg(any(feature = "htsjdk-jni", feature = "jvm-free"))]
pub use indels::leftAlignIndels;
#[cfg(any(feature = "htsjdk-jni", feature = "jvm-free"))]
mod indels {
    use super::{normalizeSlices, CigarElement};
    use crate::{
        cigar_builder::{CigarBuilder, CigarBuilderResult},
        cigar_utils::operation,
        failure::HtsResult,
    };
    #[cfg(feature = "htsjdk-jni")]
    use crate::kmer::invalid;

    #[cfg(not(feature = "htsjdk-jni"))]
    #[track_caller]
    fn invalid(message: impl std::fmt::Display) -> crate::failure::Failure {
        crate::queryname_sam::exception("java.lang.IllegalArgumentException", message)
    }

    pub fn leftAlignIndels(
        cigar: &[CigarElement],
        reference: &[u8],
        read: &[u8],
        readStart: i32,
    ) -> HtsResult<CigarBuilderResult> {
        if readStart < 0 {
            return Err(invalid(
                "read start within reference base array must be non-negative",
            ));
        }
        let Some(last) = cigar
            .iter()
            .rposition(|e| matches!(e.operator, b'I' | b'D'))
        else {
            return Ok(CigarBuilderResult {
                cigar: cigar.to_vec(),
                leading: 0,
                trailing: 0,
            });
        };
        let refEnd = |c: &[CigarElement]| {
            readStart
                + c.iter()
                    .filter(|e| e.consumes_reference_bases)
                    .map(|e| e.length)
                    .sum::<i32>()
        };
        if refEnd(&cigar[..=last]) > reference.len() as i32 {
            return Err(invalid("read goes past end of reference"));
        }
        let mut reversed = Vec::with_capacity(cigar.len());
        let mut ranges = [refEnd(cigar), read.len() as i32].map(|p| p..p);
        // Pending indels remain in the two half-open ranges until an alignment
        // block absorbs the shift or we run out of bases to its left.
        for (n, &el) in cigar.iter().enumerate().rev() {
            let consumes = [el.consumes_reference_bases, el.consumes_read_bases];
            let isIndel = matches!(el.operator, b'D' | b'I');
            if isIndel || ranges.iter().all(|r| r.start == r.end) {
                for (r, used) in ranges.iter_mut().zip(consumes) {
                    if used {
                        r.start -= el.length;
                        if !isIndel {
                            r.end = r.start;
                        }
                    }
                }
                if !isIndel {
                    reversed.push(el)
                }
                continue;
            }
            let aligned = matches!(el.operator, b'M' | b'=' | b'X');
            let limit = if aligned { el.length } else { 0 };
            let (left, right) =
                normalizeSlices(&[reference, read], &mut ranges, limit, true).map_err(invalid)?;
            reversed.push(operation(b'M', right));
            let extra = (-left).max(0);
            let remaining = el.length - left.max(0);
            if n == 0 || left < limit || !aligned {
                for ((r, used), op) in ranges.iter_mut().zip(consumes).zip(*b"DI") {
                    reversed.push(operation(op, r.end - r.start));
                    r.start -= extra + if used { remaining } else { 0 };
                    r.end = r.start;
                }
            }
            reversed.push(operation(b'M', extra));
            reversed.push(CigarElement {
                length: remaining,
                ..el
            });
        }
        if ranges[1].start != 0 {
            return Err(invalid(
                "Given cigar does not account for all bases of the read",
            ));
        }
        for (r, op) in ranges.iter().zip(*b"DI") {
            reversed.push(operation(op, r.end - r.start))
        }
        let mut builder = CigarBuilder::default();
        for el in reversed.into_iter().rev() {
            builder.add(el)?;
        }
        builder.makeAndRecordDeletionsRemovedResult()
    }
}

#[cfg(any(
    all(feature = "htsjdk-jni", feature = "jdk-math"),
    all(feature = "jvm-free", not(feature = "htsjdk-jni"))
))]
pub use realignment::{applyCigarToCigar, createReadAlignedToRef, HAPLOTYPE_TAG};
#[cfg(all(feature = "jvm-free", not(feature = "htsjdk-jni")))]
pub(crate) use realignment::createReadAlignedToRefWithWorkspace;

#[cfg(any(
    all(feature = "htsjdk-jni", feature = "jdk-math"),
    all(feature = "jvm-free", not(feature = "htsjdk-jni"))
))]
mod realignment {
    use super::{leftAlignIndels, trimCigarByBases, CigarElement};
    #[cfg(feature = "htsjdk-jni")]
    use crate::{
        cigar_builder::CigarBuilder,
        cigar_utils::operation,
        haplotype::Haplotype,
        instance_method::invoke,
        pairhmm_input_score_imputator::PairHMMReadAdapter,
        read_clipper::hardClipPairHMMRead,
        reference_types::{Failure, HtsResult},
        smith_waterman::{OverhangStrategy, Parameters},
        smith_waterman_aligner::SmithWatermanAligner,
    };
    #[cfg(feature = "htsjdk-jni")]
    use jni::{
        objects::{GlobalRef, JObject, JString, JValue},
        JNIEnv,
    };
    #[cfg(not(feature = "htsjdk-jni"))]
    use crate::{cigar_builder::CigarBuilder, cigar_utils::operation, failure::{Failure, HtsResult}};
    use std::fmt::Write;

    pub const HAPLOTYPE_TAG: &str = "HC";

    fn readStartOnReferenceHaplotype(
        haplotypeVsRefCigar: &[CigarElement],
        start: i32,
    ) -> HtsResult<i32> {
        if start == 0 {
            return Ok(0);
        }
        let mut reference = 0;
        let mut hap = 0;
        for element in haplotypeVsRefCigar {
            if element.consumes_reference_bases {
                reference += element.length;
            }
            if element.consumes_read_bases {
                hap += element.length;
            }
            if hap >= start {
                return Ok(reference
                    - if element.consumes_reference_bases {
                        hap - start
                    } else {
                        0
                    });
            }
        }
        Err(Failure(
            3,
            "java.lang.IllegalArgumentException: Cigar doesn't reach the read start".into(),
        ))
    }

    fn appendClippedElementsFromCigarToCigar(
        aligned: &[CigarElement],
        original: &[CigarElement],
    ) -> HtsResult<Vec<CigarElement>> {
        let mut first = 0;
        let mut last = original
            .len()
            .checked_sub(1)
            .ok_or_else(|| Failure(3, "java.lang.NullPointerException".into()))?;
        while first != last && matches!(original[first].operator, b'S' | b'H') {
            first += 1
        }
        while first != last && matches!(original[last].operator, b'S' | b'H') {
            last -= 1
        }
        Ok([&original[..first], aligned, &original[last + 1..]].concat())
    }

    /// GATK's CigarPairTransform groups EQ and X with M, and S with I.
    fn getTransformer(a: u8, b: u8) -> HtsResult<(Option<u8>, i32, i32)> {
        let group = |op| match op {
            b'=' | b'X' => b'M',
            b'S' => b'I',
            _ => op,
        };
        Ok(match (group(a), group(b)) {
            (b'M', b'M') => (Some(b'M'), 1, 1),
            (b'M', b'I') => (Some(b'I'), 1, 1),
            (b'M' | b'D', b'D') => (Some(b'D'), 0, 1),
            (b'D', b'M') => (Some(b'D'), 1, 1),
            (b'D', b'I') => (None, 1, 1),
            (b'I', b'M' | b'I' | b'D') => (Some(b'I'), 1, 0),
            _ => {
                return Err(Failure(
                    3,
                    format!(
                        "java.lang.IllegalStateException: No transformer for operators {} and {}",
                        char::from(a),
                        char::from(b)
                    ),
                ))
            }
        })
    }

    pub fn applyCigarToCigar(
        first: &[CigarElement],
        second: &[CigarElement],
    ) -> HtsResult<Vec<CigarElement>> {
        let mut builder = CigarBuilder::default();
        let (mut i, mut j, mut x, mut y) = (0, 0, 0, 0);
        while i < first.len() && j < second.len() {
            let (a, b) = (&first[i], &second[j]);
            let (op, advance12, advance23) = getTransformer(a.operator, b.operator)?;
            if let Some(op) = op {
                builder.add(operation(op, 1))?;
            }
            x += advance12;
            y += advance23;
            if x == a.length {
                i += 1;
                x = 0
            }
            if y == b.length {
                j += 1;
                y = 0
            }
        }
        builder.make()
    }

    fn readLength(cigar: &[CigarElement]) -> i32 {
        cigar
            .iter()
            .filter(|x| x.consumes_read_bases)
            .map(|x| x.length)
            .sum()
    }
    fn cigarText(cigar: &[CigarElement]) -> String {
        let mut text = String::new();
        for e in cigar {
            write!(text, "{}{}", e.length, char::from(e.operator)).unwrap();
        }
        text
    }

    #[cfg(not(feature = "htsjdk-jni"))]
    pub fn createReadAlignedToRef(
        originalRead: &ruhtsjdk::htsjdk::samtools::SAMRecord,
        haplotype: &crate::haplotype_native::Haplotype,
        refHaplotype: &crate::haplotype_native::Haplotype,
        referenceStart: i32,
        isInformative: bool,
        readToHaplotypeSWParameters: crate::smith_waterman::Parameters,
    ) -> HtsResult<ruhtsjdk::htsjdk::samtools::SAMRecord> {
        createReadAlignedToRefWithWorkspace(
            originalRead,
            haplotype,
            refHaplotype,
            referenceStart,
            isInformative,
            readToHaplotypeSWParameters,
            &mut crate::smith_waterman::Workspace::default(),
        )
    }

    #[cfg(not(feature = "htsjdk-jni"))]
    pub(crate) fn createReadAlignedToRefWithWorkspace(
        originalRead: &ruhtsjdk::htsjdk::samtools::SAMRecord,
        haplotype: &crate::haplotype_native::Haplotype,
        refHaplotype: &crate::haplotype_native::Haplotype,
        referenceStart: i32,
        isInformative: bool,
        readToHaplotypeSWParameters: crate::smith_waterman::Parameters,
        workspace: &mut crate::smith_waterman::Workspace,
    ) -> HtsResult<ruhtsjdk::htsjdk::samtools::SAMRecord> {
        use crate::{
            clipping_op_native::{converted, elements, position},
            queryname_sam::{exception, sam_error},
            read_clipper_native::ReadClipper,
            smith_waterman::{Operator, OverhangStrategy},
        };
        use ruhtsjdk::htsjdk::samtools::{CigarOperator, SAMTagValue};
        if haplotype.getCigar().is_none() {
            return Err(exception(
                "java.lang.IllegalArgumentException",
                "The input is null",
            ));
        }
        if referenceStart < 1 {
            return Err(exception(
                "java.lang.IllegalArgumentException",
                format!("reference start much be >= 1 but got {referenceStart}"),
            ));
        }
        let originalCigar = originalRead.getCigar().map_err(sam_error)?;
        // Only a read with soft clips needs a temporary hard-clipped copy.
        let mut clipped;
        let readMinusSoftClips = if originalCigar
            .getCigarElements()
            .iter()
            .any(|e| e.getOperator() == CigarOperator::S)
        {
            clipped = originalRead.clone();
            ReadClipper::hardClipSoftClippedBases(&mut clipped)?;
            &clipped
        } else {
            originalRead
        };
        let bases = readMinusSoftClips
            .tryGetReadBases()
            .map_err(sam_error)?
            .unwrap_or_default();
        let length = originalRead.getReadLength();
        let softClippedBases = length.wrapping_sub(readMinusSoftClips.getReadLength());
        let alignment = workspace.align(
            haplotype.getBases(),
            bases,
            readToHaplotypeSWParameters,
            OverhangStrategy::SoftClip,
        )
        .map_err(|e| exception("java.lang.IllegalArgumentException", e))?;
        let offset = alignment.alignment_offset;
        if offset == -1 {
            return Ok(originalRead.clone());
        }
        // If all three mappings agree on a single M, projecting through the
        // padded haplotype and reattaching retained hard clips reproduces
        // precisely the original CIGAR. Keep the ordinary SAM setters so
        // invalidation of the original BAM representation stays identical.
        if let (Some([hap]), [sw]) = (haplotype.getCigar(), alignment.cigar.as_slice()) {
            let retained = originalCigar.getCigarElements();
            let matching = |e: &ruhtsjdk::htsjdk::samtools::CigarElement| {
                e.getOperator() == CigarOperator::M && e.getLength() == length && length > 0
            };
            let hard = |e: &ruhtsjdk::htsjdk::samtools::CigarElement| {
                e.getOperator() == CigarOperator::H && e.getLength() > 0
            };
            if hap.operator == b'M'
                && hap.length > 0
                && hap.length <= i32::MAX - 1000
                && hap.length as usize == haplotype.getBases().len()
                && matches!(sw.operator, Operator::Match)
                && sw.length == length as usize
                && offset >= 0
                && offset <= hap.length - length
                && match retained {
                    [m] => matching(m),
                    [l, m] => (hard(l) && matching(m)) || (matching(l) && hard(m)),
                    [l, m, r] => hard(l) && matching(m) && hard(r),
                    _ => false,
                }
            {
                let mut copiedRead = originalRead.clone();
                if isInformative {
                    copiedRead
                        .setAttribute(HAPLOTYPE_TAG, SAMTagValue::Integer(haplotype.hashCode()))
                        .map_err(|e| sam_error(e.into()))?;
                }
                let start = referenceStart
                    .wrapping_add(haplotype.getAlignmentStartHapwrtRef())
                    .wrapping_add(offset);
                position(&mut copiedRead, start)?;
                copiedRead.setCigar(originalCigar.clone());
                return Ok(copiedRead);
            }
        }
        let mut builder = CigarBuilder::default();
        for e in alignment.cigar {
            let op = match e.operator {
                Operator::Match => b'M',
                Operator::Insertion => b'I',
                Operator::Deletion => b'D',
                Operator::SoftClip => b'S',
            };
            builder.add(operation(op, e.length as i32))?;
        }
        let swCigar = builder.make()?;
        let mut copiedRead = originalRead.clone();
        if isInformative {
            copiedRead
                .setAttribute(HAPLOTYPE_TAG, SAMTagValue::Integer(haplotype.hashCode()))
                .map_err(|e| sam_error(e.into()))?;
        }
        let padded = haplotype.getConsolidatedPaddedCigar(1000)?;
        let start = readStartOnReferenceHaplotype(&padded, offset)?;
        let absolute = referenceStart
            .wrapping_add(haplotype.getAlignmentStartHapwrtRef())
            .wrapping_add(start);
        let hap = trimCigarByBases(&padded, offset, readLength(&padded) - 1)?;
        let haplotypeToRef = hap.getCigar();
        let projected = applyCigarToCigar(&swCigar, haplotypeToRef)?;
        let left = leftAlignIndels(&projected, refHaplotype.getBases(), bases, start)?;
        position(
            &mut copiedRead,
            absolute.wrapping_add(left.getLeadingDeletionBasesRemoved()),
        )?;
        let newCigar =
            appendClippedElementsFromCigarToCigar(left.getCigar(), &elements(originalCigar))?;
        copiedRead.setCigar(converted(Ok(newCigar))?);
        if readLength(left.getCigar()).wrapping_add(softClippedBases) != length {
            let referenceLength = |c: &[CigarElement]| {
                c.iter()
                    .filter(|e| e.consumes_reference_bases)
                    .map(|e| e.length)
                    .sum::<i32>()
            };
            let name = copiedRead.getReadName().unwrap_or("null");
            let text = if copiedRead
                .getCigar()
                .map_err(sam_error)?
                .getCigarElements()
                .is_empty()
            {
                format!("{name} UNMAPPED")
            } else {
                format!(
                    "{name} {}:{}-{}",
                    copiedRead.getReferenceName(),
                    copiedRead.getAlignmentStart(),
                    copiedRead.getAlignmentEnd().map_err(sam_error)?
                )
            };
            return Err(exception("org.broadinstitute.hellbender.exceptions.GATKException",format!(
                "Cigar {} with read length {} != read length {length} for read {text}\nhapToRef {} length {}/{}\nreadToHap {} length {}/{}",
                cigarText(left.getCigar()),readLength(left.getCigar()),cigarText(haplotypeToRef),readLength(haplotypeToRef),referenceLength(haplotypeToRef),cigarText(&swCigar),readLength(&swCigar),referenceLength(&swCigar)
            )));
        }
        Ok(copiedRead)
    }

    #[cfg(feature = "htsjdk-jni")]
    fn swCigar(env: &mut JNIEnv, cigar: &JObject) -> HtsResult<Vec<CigarElement>> {
        let mut builder = CigarBuilder::default();
        let count = invoke!(env, cigar, "numCigarElements", "()I", &[])?.i()?;
        for i in 0..count {
            let e = invoke!(
                env,
                cigar,
                "getCigarElement",
                "(I)Lhtsjdk/samtools/CigarElement;",
                &[i.into()]
            )?
            .l()?;
            let length = invoke!(env, &e, "getLength", "()I", &[])?.i()?;
            let op = invoke!(
                env,
                &e,
                "getOperator",
                "()Lhtsjdk/samtools/CigarOperator;",
                &[]
            )?
            .l()?;
            let token = env
                .call_static_method(
                    "htsjdk/samtools/CigarOperator",
                    "enumToCharacter",
                    "(Lhtsjdk/samtools/CigarOperator;)B",
                    &[(&op).into()],
                )?
                .b()?;
            builder.add(operation(token as u8, length))?;
            env.delete_local_ref(op)?;
            env.delete_local_ref(e)?;
        }
        builder.make()
    }
    #[cfg(feature = "htsjdk-jni")]
    fn setPosition(env: &mut JNIEnv, read: &JObject, start: i32) -> HtsResult<()> {
        let contig = JString::from(
            invoke!(env, read, "getReferenceName", "()Ljava/lang/String;", &[])?.l()?,
        );
        let star = env.new_string("*")?;
        if contig.is_null()
            || invoke!(
                env,
                &star,
                "equals",
                "(Ljava/lang/Object;)Z",
                &[(&contig).into()]
            )?
            .z()?
            || start < 1
        {
            let name = if contig.is_null() {
                String::from("null")
            } else {
                env.get_string(&contig)?.into()
            };
            return Err(Failure(3,format!("java.lang.IllegalArgumentException: contig must be non-null and not equal to *, and start must be >= 1\nContig: {name}\nStart: {start}")));
        }
        invoke!(
            env,
            read,
            "setReferenceName",
            "(Ljava/lang/String;)V",
            &[(&contig).into()]
        )?;
        invoke!(env, read, "setAlignmentStart", "(I)V", &[start.into()])?;
        invoke!(env, read, "setReadUnmappedFlag", "(Z)V", &[JValue::Bool(0)])?;
        Ok(())
    }
    #[cfg(feature = "htsjdk-jni")]
    #[allow(clippy::too_many_arguments)]
    pub fn createReadAlignedToRef(
        env: &mut JNIEnv,
        adapter: &PairHMMReadAdapter,
        originalRead: &GlobalRef,
        haplotype: &Haplotype,
        refHaplotype: &Haplotype,
        referenceStart: i32,
        isInformative: bool,
        aligner: &mut SmithWatermanAligner,
        parameters: Parameters,
    ) -> HtsResult<GlobalRef> {
        if haplotype.getCigar().is_none() {
            return Err(Failure(
                3,
                "java.lang.IllegalArgumentException: The input is null".into(),
            ));
        }
        if referenceStart < 1 {
            return Err(Failure(3,format!("java.lang.IllegalArgumentException: reference start much be >= 1 but got {referenceStart}")));
        }
        env.with_local_frame(128, |env| {
            let orig = originalRead.as_obj();
            let obj = env.new_local_ref(orig)?;
            let clipped = hardClipPairHMMRead(adapter, env, obj)?;
            let length = invoke!(env, orig, "getReadLength", "()I", &[])?.i()?;
            let bases = adapter.read(env, clipped)?.0.getBasesNoCopy()?;
            let soft = length - bases.len() as i32;
            let alignment = aligner
                .align(
                    env,
                    haplotype.getBases(),
                    &bases,
                    parameters,
                    OverhangStrategy::SoftClip,
                )
                .map_err(|e| Failure(3, e.to_string()))?;
            let offset = alignment.getAlignmentOffset();
            if offset == -1 {
                return Ok(originalRead.clone());
            }
            let sw = swCigar(env, alignment.getCigar())?;
            let copy = invoke!(env, orig, "clone", "()Ljava/lang/Object;", &[])?.l()?;
            if isInformative {
                let key = env.new_string(HAPLOTYPE_TAG)?;
                let hash = haplotype.hashCode(env)?;
                let value = env
                    .call_static_method(
                        "java/lang/Integer",
                        "valueOf",
                        "(I)Ljava/lang/Integer;",
                        &[hash.into()],
                    )?
                    .l()?;
                invoke!(
                    env,
                    &copy,
                    "setAttribute",
                    "(Ljava/lang/String;Ljava/lang/Object;)V",
                    &[(&key).into(), (&value).into()]
                )?;
            }
            let padded = haplotype.getConsolidatedPaddedCigar(1000)?;
            let start = readStartOnReferenceHaplotype(&padded, offset)?;
            let absolute = referenceStart
                .wrapping_add(haplotype.getAlignmentStartHapwrtRef())
                .wrapping_add(start);
            let hap = trimCigarByBases(&padded, offset, readLength(&padded) - 1)?;
            let projected = applyCigarToCigar(&sw, hap.getCigar())?;
            let left = leftAlignIndels(&projected, refHaplotype.getBases(), &bases, start)?;
            setPosition(
                env,
                &copy,
                absolute.wrapping_add(left.getLeadingDeletionBasesRemoved()),
            )?;
            let obj = env.new_local_ref(orig)?;
            let original = adapter
                .read(env, obj)?
                .0
                .getCigarElementsWith(|name, len| {
                    operation(
                        if name == "EQ" {
                            b'='
                        } else {
                            name.as_bytes()[0]
                        },
                        len,
                    )
                })?;
            let new = appendClippedElementsFromCigarToCigar(left.getCigar(), &original)?;
            let text = env.new_string(cigarText(&new))?;
            let cigar = env
                .call_static_method(
                    "htsjdk/samtools/TextCigarCodec",
                    "decode",
                    "(Ljava/lang/String;)Lhtsjdk/samtools/Cigar;",
                    &[(&text).into()],
                )?
                .l()?;
            invoke!(
                env,
                &copy,
                "setCigar",
                "(Lhtsjdk/samtools/Cigar;)V",
                &[(&cigar).into()]
            )?;
            if readLength(left.getCigar()) + soft != length {
                return Err(Failure(
                    3,
                    format!(
                        "Cigar {} with read length {} != read length {length}",
                        cigarText(left.getCigar()),
                        readLength(left.getCigar())
                    ),
                ));
            }
            Ok(env.new_global_ref(copy)?)
        })
    }
}

/// HaplotypeCaller applies this after clipping and before genotyping.
/// Hard clips are outside the read length and are not subtracted again.
#[cfg(all(feature = "jvm-free", not(feature = "htsjdk-jni")))]
pub fn unclippedReadLength(
    read: &ruhtsjdk::htsjdk::samtools::SAMRecord,
) -> crate::failure::HtsResult<i32> {
    use ruhtsjdk::htsjdk::samtools::CigarOperator;
    let cigar = read.getCigar().map_err(|err| crate::queryname_sam::exception(err.className(), err))?;
    let mut softClippedBases = 0i32;
    for element in cigar.getCigarElements() {
        if element.getOperator() == CigarOperator::S {
            softClippedBases = softClippedBases.wrapping_add(element.getLength());
        }
    }
    Ok(read.getReadLength().wrapping_sub(softClippedBases))
}
