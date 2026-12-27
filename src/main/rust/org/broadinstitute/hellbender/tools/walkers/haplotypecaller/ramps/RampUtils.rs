//! Debugging and verification of the SAM-backed RampedHaplotypeCaller path.
#![allow(non_snake_case)]
use crate::{
    failure::HtsResult,
    haplotype_native::Haplotype,
    queryname_sam::{exception, sam_error},
    read_utils_native::{getSoftEnd, getSoftStart},
    read_walker_native::mapped,
};
use ruhtsjdk::htsjdk::samtools::SAMRecord;
use rupicard_jdk::java::lang::j_str::JStr;
use std::borrow::Borrow;

/// Java String.compareTo returns a UTF-16 code-unit difference or the
/// difference in lengths, rather than only the sign of the comparison.
fn compareTo(a: &str, b: &str) -> i32 {
    let a = JStr::from(a);
    let b = JStr::from(b);
    for (&x, &y) in a.as_units().iter().zip(b.as_units()) {
        if x != y {
            return i32::from(x) - i32::from(y);
        }
    }
    a.length().wrapping_sub(b.length())
}
fn commonToString(r: &SAMRecord) -> HtsResult<String> {
    let name = r.getReadName().unwrap_or("null");
    if !mapped(r) || r.getCigar().map_err(sam_error)?.isEmpty() {
        return Ok(format!("{name} UNMAPPED"));
    }
    Ok(format!(
        "{name} {}:{}-{}",
        r.getReferenceName(),
        r.getAlignmentStart(),
        r.getAlignmentEnd().map_err(sam_error)?
    ))
}

pub struct GATKReadComparator;
impl GATKReadComparator {
    pub fn compare(o1: &SAMRecord, o2: &SAMRecord) -> HtsResult<i32> {
        let mut delta =
            i32::from(o1.getReadNegativeStrandFlag()) - i32::from(o2.getReadNegativeStrandFlag());
        if delta == 0 {
            delta = compareTo(&commonToString(o1)?, &commonToString(o2)?);
        }
        if delta == 0 {
            delta = compareTo(
                &o1.getReadString().map_err(sam_error)?,
                &o2.getReadString().map_err(sam_error)?,
            );
        }
        if delta == 0 {
            // SAM Phred scores are ASCII byte values, not FASTQ text.
            let a = o1
                .tryGetBaseQualities()
                .map_err(sam_error)?
                .unwrap_or_default();
            let b = o2
                .tryGetBaseQualities()
                .map_err(sam_error)?
                .unwrap_or_default();
            delta = compareTo(&String::from_utf8_lossy(a), &String::from_utf8_lossy(b));
        }
        // The GATK adapter exposes position zero for an unmapped read even
        // if the underlying record carries an assigned coordinate.
        let start = |r: &SAMRecord| if mapped(r) { r.getAlignmentStart() } else { 0 };
        let end = |r: &SAMRecord| {
            if mapped(r) {
                r.getAlignmentEnd().map_err(sam_error)
            } else {
                Ok(0)
            }
        };
        let softStart = |r: &SAMRecord| -> HtsResult<i32> {
            Ok(getSoftStart(r)?
                .wrapping_sub(r.getAlignmentStart())
                .wrapping_add(start(r)))
        };
        let softEnd = |r: &SAMRecord| -> HtsResult<i32> {
            Ok(getSoftEnd(r)?
                .wrapping_sub(r.getAlignmentEnd().map_err(sam_error)?)
                .wrapping_add(end(r)?))
        };
        let unclippedStart = |r: &SAMRecord| {
            if mapped(r) {
                r.getUnclippedStart().map_err(sam_error)
            } else {
                Ok(0)
            }
        };
        let unclippedEnd = |r: &SAMRecord| {
            if mapped(r) {
                r.getUnclippedEnd().map_err(sam_error)
            } else {
                Ok(0)
            }
        };
        if delta == 0 {
            delta = softStart(o1)?.wrapping_sub(softStart(o2)?);
        }
        if delta == 0 {
            delta = softEnd(o1)?.wrapping_sub(softEnd(o2)?);
        }
        if delta == 0 {
            delta = start(o1).wrapping_sub(start(o2));
        }
        if delta == 0 {
            delta = end(o1)?.wrapping_sub(end(o2)?);
        }
        if delta == 0 {
            delta = unclippedStart(o1)?.wrapping_sub(unclippedStart(o2)?);
        }
        if delta == 0 {
            delta = unclippedEnd(o1)?.wrapping_sub(unclippedEnd(o2)?);
        }
        Ok(delta)
    }
}

pub struct HaplotypeComparator;
impl HaplotypeComparator {
    pub fn compare(o1: &Haplotype, o2: &Haplotype) -> HtsResult<i32> {
        let mut delta = i32::from(o1.isReference()) - i32::from(o2.isReference());
        if delta != 0 {
            return Ok(delta);
        }
        let missing = || {
            exception(
                "java.lang.NullPointerException",
                r#"Cannot invoke "htsjdk.samtools.util.Locatable.getContig()" because "this.genomeLocation" is null"#,
            )
        };
        let a = o1.getGenomeLocation().ok_or_else(missing)?;
        let b = o2.getGenomeLocation().ok_or_else(missing)?;
        delta = compareTo(a.getContig(), b.getContig());
        if delta == 0 {
            delta = a.getStart().wrapping_sub(b.getStart());
        }
        if delta == 0 {
            delta = a.getEnd().wrapping_sub(b.getEnd());
        }
        if delta == 0 {
            // Deliberately do not use Double.compare: NaN or a signed-zero
            // difference falls through to the allele strings.
            let d = o1.getScore() - o2.getScore();
            if d < 0.0 {
                return Ok(-1);
            }
            if d > 0.0 {
                return Ok(1);
            }
            delta = compareTo(
                &String::from_utf8_lossy(o1.getBases()),
                &String::from_utf8_lossy(o2.getBases()),
            );
        }
        Ok(delta)
    }
}

/// Sort references stably. Only this optional diagnostic path needs to
/// propagate a fallible comparison, without mutating either collection.
fn sorted<T>(
    mut values: Vec<&T>,
    compare: impl Fn(&T, &T) -> HtsResult<i32>,
) -> HtsResult<Vec<&T>> {
    for i in 1..values.len() {
        let (mut left, mut right) = (0, i);
        while left < right {
            let mid = (left + right) / 2;
            if compare(values[i], values[mid])? < 0 {
                right = mid;
            } else {
                left = mid + 1;
            }
        }
        if left != i {
            values[left..=i].rotate_right(1);
        }
    }
    Ok(values)
}

pub fn compareHaplotypes(c1: &[Haplotype], c2: &[Haplotype]) -> HtsResult<()> {
    if c1.len() != c2.len() {
        return Err(exception(
            "java.lang.RuntimeException",
            format!(
                "haplotype size verification failed: {} vs {}",
                c1.len(),
                c2.len()
            ),
        ));
    }
    let l1 = sorted(c1.iter().collect(), HaplotypeComparator::compare)?;
    let l2 = sorted(c2.iter().collect(), HaplotypeComparator::compare)?;
    for (i, (a, b)) in l1.into_iter().zip(l2).enumerate() {
        if HaplotypeComparator::compare(a, b)? != 0 {
            return Err(exception(
                "java.lang.RuntimeException",
                format!("haplotype failed verification on index {i}"),
            ));
        }
    }
    Ok(())
}

pub fn compareReads<R: Borrow<SAMRecord>, S: Borrow<SAMRecord>>(
    c1: &[R],
    c2: &[S],
    mut error: impl FnMut(&str),
) -> HtsResult<()> {
    if c1.len() != c2.len() {
        return Err(exception(
            "java.lang.RuntimeException",
            format!(
                "reads size verification failed: {} vs {}",
                c1.len(),
                c2.len()
            ),
        ));
    }
    let l1 = sorted(
        c1.iter().map(Borrow::borrow).collect(),
        GATKReadComparator::compare,
    )?;
    let l2 = sorted(
        c2.iter().map(Borrow::borrow).collect(),
        GATKReadComparator::compare,
    )?;
    for (i, (a, b)) in l1.into_iter().zip(l2).enumerate() {
        if GATKReadComparator::compare(a, b)? != 0 {
            error(&format!("l1 read: {}", readInfo(a)?));
            error(&format!("l2 read: {}", readInfo(b)?));
            return Err(exception(
                "java.lang.RuntimeException",
                format!("reads failed verification on index {i}"),
            ));
        }
    }
    Ok(())
}

pub fn readInfo(read: &SAMRecord) -> HtsResult<String> {
    let prefix = if read.getSupplementaryAlignmentFlag() {
        "1,"
    } else {
        "0,"
    };
    Ok(format!("{prefix}{}", read.toString().map_err(sam_error)?))
}

pub fn logReads<R: Borrow<SAMRecord>>(
    debugReadsParam: Option<&str>,
    message: &str,
    reads: &[R],
    mut info: impl FnMut(&str),
) -> HtsResult<()> {
    let Some(mut debugReads) = debugReadsParam else {
        return Ok(());
    };
    // String.split("\\|") drops trailing empty fields. Only use the first
    // two tokens when there is a second surviving token.
    if let Some((filter, tail)) = debugReads.trim_end_matches('|').split_once('|') {
        if !message.contains(filter) {
            return Ok(());
        }
        debugReads = tail.split('|').next().unwrap_or("");
    }
    info(&format!("{message}, {} reads", reads.len()));
    let names = (debugReads != "ALL").then(|| {
        let trimmed = debugReads.trim_end_matches(',');
        if trimmed.is_empty() && !debugReads.is_empty() {
            Vec::new()
        } else {
            trimmed.split(',').collect::<Vec<_>>()
        }
    });
    for value in reads {
        let read = value.borrow();
        if names
            .as_ref()
            .is_none_or(|keys| read.getReadName().is_some_and(|name| keys.contains(&name)))
        {
            info(&readInfo(read)?);
        }
    }
    Ok(())
}
