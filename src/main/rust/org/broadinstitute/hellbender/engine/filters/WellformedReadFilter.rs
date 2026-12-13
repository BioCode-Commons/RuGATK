//! WellformedReadFilter.createFilter in upstream predicate order.
use crate::{read_walker::source::Header, reference_types::HtsResult, sam_record_read::ReadData};
pub(crate) fn test(read: &mut ReadData, header: &Header) -> HtsResult<bool> {
    let (mapped, cached_index) = read.mappedWithHeader(Some(header))?;
    if mapped {
        let start = read.getStart()?;
        if start <= 0 || read.getEnd()?.wrapping_sub(start).wrapping_add(1) < 0 {
            return Ok(false);
        }
        let index = match cached_index {
            Some(index) => index,
            None => read.getReferenceIndexIn(header)?,
        };
        let Some((_, length)) = usize::try_from(index).ok().and_then(|i| header.seqs.get(i)) else {
            return Ok(false);
        };
        if start > *length {
            return Ok(false);
        }
    }
    if !read.hasReadGroup()? {
        return Ok(false);
    }
    let length = read.getLength()?;
    Ok(length == read.getBaseQualityCount()?
        && (!mapped || length as i32 == read.cigarReadLength()?)
        && length > 0
        && !read.cigarContainsNOperator()?)
}
