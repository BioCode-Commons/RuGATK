#![allow(non_snake_case)]
#[cfg(feature = "htsjdk-jni")]
use crate::{
    base_utils::HmerIterator,
    reference_types::{Failure, HtsResult},
    sam_record_read::ReadData,
};
#[cfg(not(feature = "htsjdk-jni"))]
use crate::{base_utils::HmerIterator, failure::{Failure, HtsResult}};

#[cfg(feature = "htsjdk-jni")]
pub(crate) trait FilterImpl {
    fn getValuesOfInterest(&self, read: &mut ReadData) -> HtsResult<Option<Vec<u8>>>;
    fn testHmer(&self, values: &[u8], ofs: usize, length: usize) -> HtsResult<bool>;
}

pub(crate) fn valueAt(values: &[u8], index: usize) -> HtsResult<u8> {
    values.get(index).copied().ok_or_else(|| Failure(3, format!(
        "java.lang.ArrayIndexOutOfBoundsException: Index {index} out of bounds for length {}", values.len()
    )))
}

pub(crate) fn isPalindrome(values: &[u8], ofs: usize, length: usize) -> HtsResult<bool> {
    for i in 0..length / 2 {
        if valueAt(values, ofs + i)? != valueAt(values, ofs + length - 1 - i)? {
            return Ok(false);
        }
    }
    Ok(true)
}

#[cfg(feature = "htsjdk-jni")]
pub(crate) fn test(read: &mut ReadData, filter: &impl FilterImpl) -> HtsResult<bool> {
    use crate::java_stack_trace::{AtJavaSite,Site};
    let site = |line| Site::new("org.broadinstitute.hellbender.engine.filters.flow.FlowBasedHmerBasedReadFilterHelper",
        "test","FlowBasedHmerBasedReadFilterHelper.java",line);
    let Some(values) = filter.getValuesOfInterest(read).at_pending(read.env, site(41))? else {
        return Ok(false);
    };
    let startHardClipped = read.endIsHardClipped(true).at_pending(read.env,site(46))?;
    let endHardClipped = read.endIsHardClipped(false).at_pending(read.env,site(47))?;
    let bases = read.getBasesNoCopy()?;
    testHmers(&bases, startHardClipped, endHardClipped, |ofs, len| filter.testHmer(&values, ofs, len))
}

fn testHmers(
    bases: &[u8], startHardClipped: bool, endHardClipped: bool,
    mut testHmer: impl FnMut(usize, usize) -> HtsResult<bool>,
) -> HtsResult<bool> {
    let mut iter = HmerIterator::new(bases);
    let mut ofs = 0;
    while iter.hasNext() {
        let (_, length) = iter.next()?;
        let first = ofs == 0;
        let last = !iter.hasNext();
        if !(first && startHardClipped || last && endHardClipped)
            && !testHmer(ofs, length)?
        {
            return Ok(false);
        }
        ofs += length;
    }
    Ok(true)
}

#[cfg(feature = "jvm-free")]
pub(crate) fn getValuesOfInterest(
    read: &ruhtsjdk::htsjdk::samtools::SAMRecord,
) -> HtsResult<Option<Vec<u8>>> {
    use ruhtsjdk::htsjdk::samtools::SAMTagValue;
    // getAttributeAsByteArray makes a defensive copy of Java byte arrays.
    match read.getAttribute("tp").map_err(|e| Failure(3, e.to_string()))? {
        None => Ok(None),
        Some(SAMTagValue::ByteArray(values)) => Ok(Some(values.toVec())),
        Some(SAMTagValue::String(s)) => Ok(Some(s.as_bytes().to_vec())),
        _ => Err(Failure(3, "org.broadinstitute.hellbender.exceptions.GATKException$ReadAttributeTypeMismatch: Attribute tp not of (or convertible to) type byte array".into())),
    }
}

#[cfg(feature = "jvm-free")]
pub(crate) fn test_native(
    read: &ruhtsjdk::htsjdk::samtools::SAMRecord,
    values: &[u8],
    testHmer: impl Fn(&[u8], usize, usize) -> HtsResult<bool>,
) -> HtsResult<bool> {
    use ruhtsjdk::htsjdk::samtools::CigarOperator;
    let elements = read.getCigarOrNull().map_err(|e| Failure(3, e.to_string()))?
        .map_or(&[][..], |c| c.getCigarElements());
    let (Some(first), Some(last)) = (elements.first(), elements.last()) else {
        return Err(Failure(3, concat!(
            "java.lang.NullPointerException: Cannot invoke \"htsjdk.samtools.CigarElement.getOperator()\" ",
            "because the return value of \"htsjdk.samtools.Cigar.getFirstCigarElement()\" is null"
        ).into()));
    };
    let bases = read.tryGetReadBases().map_err(|e| Failure(3, e.to_string()))?.unwrap_or_default();
    testHmers(bases, first.getOperator() == CigarOperator::H, last.getOperator() == CigarOperator::H,
        |ofs, len| testHmer(values, ofs, len))
}
