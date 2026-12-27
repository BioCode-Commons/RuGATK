//! Translation between one-based inclusive and half-open SV intervals.
#![allow(non_snake_case)]
use crate::{
    failure::HtsResult, simple_interval::SimpleInterval, sv_call_record_utils::argument,
    sv_interval::SVInterval,
};
use ruhtsjdk::htsjdk::samtools::SAMSequenceDictionary;

pub(crate) fn getSampleId(
    header: &ruhtsjdk::htsjdk::samtools::SAMFileHeader,
) -> HtsResult<Option<&str>> {
    use crate::failure::Failure;
    use rupicard_jdk::java::{lang::j_str::JStr,util::hash_set::HashSet};
    let groups = header.getReadGroups();
    if let Some(first) = groups.first() {
        let sample = first.getSample();
        if groups.iter().skip(1).all(|g| g.getSample() == sample) {
            return Ok(sample);
        }
    }
    // Collectors.toSet() prints the JDK bucket traversal in its diagnostic.
    let mut sampleSet = HashSet::new();
    let unsupported = |e| Failure(69,format!("Unsupported sample name set: {e:?}"));
    for group in groups {
        sampleSet.add(group.getSample().map(JStr::from)).map_err(unsupported)?;
    }
    let mut names = Vec::new();
    for sample in sampleSet.iter().map_err(unsupported)? {
        names.push(match sample {
            Some(value) => value.to_rust_string().map_err(|e| Failure(69,e.to_string()))?,
            None => "null".to_owned(),
        });
    }
    Err(Failure(3,format!(
        "java.lang.IllegalStateException: Read groups must contain reads from one and only one sample, but we are finding the following ones in the given header: \t[{}]",
        names.join(", ")
    )))
}

pub(crate) fn getContigIDFromName(
    name: &str,
    dictionary: &SAMSequenceDictionary,
) -> HtsResult<i32> {
    let id = dictionary.getSequenceIndex(name);
    if id < 0 {
        return Err(argument(format!(
            "Contig {name} not in provided contig ID to name map"
        )));
    }
    Ok(id)
}
pub(crate) fn locatableToSVInterval(
    interval: &SimpleInterval,
    dictionary: &SAMSequenceDictionary,
) -> HtsResult<SVInterval> {
    SVInterval::new(
        getContigIDFromName(interval.getContig(), dictionary)?,
        interval.getStart(),
        interval.getEnd().wrapping_add(1),
    )
}
