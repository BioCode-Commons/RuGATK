//! The two-alignment containment and reference-order predicate.
#![allow(non_snake_case)]
use crate::sv_alignment_interval::AlignmentInterval;

pub const NO_GOOD_MAPPING_TO_NON_CANONICAL_CHROMOSOME: &str = "NONE";

pub fn hasIncompletePictureFromTwoAlignments(
    headAlignment: &AlignmentInterval,
    tailAlignment: &AlignmentInterval,
) -> bool {
    let one = &headAlignment.referenceSpan;
    let two = &tailAlignment.referenceSpan;
    if one.getContig() != two.getContig() {
        return false;
    }
    if one.contains(Some(two)) || two.contains(Some(one)) {
        return true;
    }
    if headAlignment.forwardStrand != tailAlignment.forwardStrand {
        one.overlaps(Some(two))
    } else if headAlignment.forwardStrand {
        one.getStart() > two.getStart() && one.getStart() <= two.getEnd()
    } else {
        two.getStart() > one.getStart() && two.getStart() <= one.getEnd()
    }
}
