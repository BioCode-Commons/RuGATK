//! AssemblyBasedCallerUtils.splitReadsBySample. Keep the caller's order
//! including samples with no active reads.
use crate::{
    failure::{Failure, HtsResult},
    read_walker_native::library::read_group,
    sample_list::SampleList,
};
use ruhtsjdk::htsjdk::samtools::{SAMFileHeader, SAMRecord};

pub fn splitReadsBySample(
    samplesList: &impl SampleList,
    header: &SAMFileHeader,
    reads: impl IntoIterator<Item = SAMRecord>,
) -> HtsResult<Vec<Vec<SAMRecord>>> {
    splitRecordsBySample(samplesList, header, reads)
}

pub(crate) fn splitRecordsBySample<R: std::borrow::Borrow<SAMRecord>>(
    samplesList: &impl SampleList,
    header: &SAMFileHeader,
    reads: impl IntoIterator<Item = R>,
) -> HtsResult<Vec<Vec<R>>> {
    let missing = || {
        Failure(3,"java.lang.NullPointerException: Cannot invoke \"java.util.List.add(Object)\" because the return value of \"java.util.Map.get(Object)\" is null".into())
    };
    let mut groups = (0..samplesList.numberOfSamples())
        .map(|_| Vec::new())
        .collect::<Vec<_>>();
    let mut key = Vec::new();
    for read in reads {
        let name = header
            .getReadGroup(read_group(read.borrow())?)
            .and_then(|rg| rg.getSample())
            .ok_or_else(missing)?;
        key.clear();
        key.extend(name.encode_utf16());
        let index = samplesList
            .indexOfSample(Some(&key))
            .map_err(|_| missing())?;
        groups
            .get_mut(index as usize)
            .ok_or_else(missing)?
            .push(read);
    }
    Ok(groups)
}
