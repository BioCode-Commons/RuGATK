//! Dictionary, strict sort order and overlap checks for copy-number records.
#![allow(non_snake_case)]
use crate::reference_types::Failure;
use crate::{reference_types::HtsResult, simple_interval::Locatable};
use std::collections::HashMap;

pub(crate) fn illegalArgument(message: impl std::fmt::Display) -> Failure {
    Failure(3, format!("java.lang.IllegalArgumentException: {message}"))
}

pub(crate) fn validateIntervals<T: Locatable>(
    intervals: &[T],
    contigs: &HashMap<String, (i32, i32)>,
    trace: bool,
) -> HtsResult<()> {
    let failure = |message: &str, line| {
        let e = illegalArgument(message);
        if trace {
            crate::java_stack_trace::Site::new("org.broadinstitute.hellbender.tools.copynumber.arguments.CopyNumberArgumentValidationUtils","validateIntervals","CopyNumberArgumentValidationUtils.java",line).native(e)
        } else {
            e
        }
    };
    if intervals.iter().any(|i| {
        let (index, length) = contigs[i.getContig().unwrap()];
        index == -1 || i.getEnd() > length
    }) {
        return Err(failure("Records contained at least one interval that did not validate against the sequence dictionary.",71));
    }
    let key = |x: &T| (contigs[x.getContig().unwrap()].0, x.getStart(), x.getEnd());
    if intervals
        .windows(2)
        .any(|pair| key(&pair[0]) >= key(&pair[1]))
    {
        return Err(failure(
            "Records were not strictly sorted in dictionary order.",
            74,
        ));
    }
    for pair in intervals.windows(2) {
        let (a, b) = (&pair[0], &pair[1]);
        if a.getContig() == b.getContig() && a.getEnd() >= b.getStart() {
            return Err(failure(
                &format!("Records contain at least two overlapping intervals: {a} and {b}"),
                81,
            ));
        }
    }
    Ok(())
}
