//! AlignmentAgreesWithHeaderReadFilter delegates to the header's dictionary.
use super::{bad_record, wellformed, HtsResult, SAMRecord, SAMSequenceDictionary};

#[inline]
pub(super) fn test(
    read: &SAMRecord,
    dictionary: &SAMSequenceDictionary,
    inverted: bool,
) -> HtsResult<bool> {
    let mapped = wellformed::mapped(read);
    // ReadFilterNegate does not forward setHeader. Reads without a position
    // avoid the first header lookup but still reach the second one.
    if inverted {
        let method = if mapped { "getSequenceIndex(String)" } else { "getSequence(int)" };
        return Err(bad_record(format!(
            "java.lang.NullPointerException: Cannot invoke \"htsjdk.samtools.SAMFileHeader.{method}\" because \"header\" is null"
        )));
    }
    Ok(!mapped || dictionary
        .getSequence(read.getReferenceName())
        .is_some_and(|seq| read.getAlignmentStart() <= seq.getSequenceLength()))
}
