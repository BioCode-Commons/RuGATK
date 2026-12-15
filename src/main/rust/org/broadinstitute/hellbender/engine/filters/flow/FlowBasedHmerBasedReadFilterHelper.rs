#![allow(non_snake_case)]
use crate::{
    base_utils::HmerIterator,
    reference_types::{Failure, HtsResult},
    sam_record_read::ReadData,
};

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
    let mut iter = HmerIterator::new(&bases);
    let mut ofs = 0;
    while iter.hasNext() {
        let (_, length) = iter.next()?;
        let first = ofs == 0;
        let last = !iter.hasNext();
        if !(first && startHardClipped || last && endHardClipped)
            && !filter.testHmer(&values, ofs, length)?
        {
            return Ok(false);
        }
        ofs += length;
    }
    Ok(true)
}
