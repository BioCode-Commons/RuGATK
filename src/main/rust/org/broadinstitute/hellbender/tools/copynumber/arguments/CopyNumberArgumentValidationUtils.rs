//! Dictionary, strict sort order and overlap checks for copy-number records.
#![allow(non_snake_case)]
#[cfg(feature = "htsjdk-jni")]
use crate::reference_types::{Failure, HtsResult};
#[cfg(feature = "jvm-free")]
use crate::failure::{Failure, HtsResult};
use crate::simple_interval::Locatable;
use std::collections::HashMap;

pub(crate) fn illegalArgument(message: impl std::fmt::Display) -> Failure {
    Failure(3, format!("java.lang.IllegalArgumentException: {message}"))
}

#[cfg(feature = "jvm-free")]
pub(crate) fn integer(
    args: &rupicard_barclay::argparser::command_line_argument_parser::ParsedArguments,
    name: &str, default: i32,
) -> HtsResult<i32> {
    use rupicard_jdk::java::lang::{integer::parseInt, j_str::JStr};
    let Some(raw) = args.get(name) else { return Ok(default); };
    parseInt(&JStr::from(raw)).map_err(|_| Failure(1, format!(
        "Argument {name} has a bad value: {raw}. Failure constructing 'Integer' from the string '{raw}'."
    )))
}

#[cfg(feature = "jvm-free")]
pub(crate) fn validateIntervalArgumentCollection(
    set: &str, exclusion_padding: i32, padding: i32, merging: &str,
) -> HtsResult<()> {
    if set != "UNION" {
        return Err(illegalArgument("Interval set rule must be set to UNION."));
    }
    if exclusion_padding != 0 {
        return Err(illegalArgument("Interval exclusion padding must be set to 0."));
    }
    if padding != 0 {
        return Err(illegalArgument("Interval padding must be set to 0."));
    }
    if merging != "OVERLAPPING_ONLY" {
        return Err(illegalArgument("Interval merging rule must be set to OVERLAPPING_ONLY."));
    }
    Ok(())
}

#[cfg(feature = "jvm-free")]
pub(crate) fn validateOutputFiles(files: &[&std::path::Path]) -> HtsResult<()> {
    for path in files {
        let absolute = if path.is_absolute() {
            path.to_path_buf()
        } else {
            std::env::current_dir().map_err(crate::variant_walker::native::user)?.join(path)
        };
        let target = if absolute.exists() { Some(absolute.as_path()) } else { absolute.parent() };
        if !target.and_then(|p| p.metadata().ok()).is_some_and(|m| !m.permissions().readonly()) {
            return Err(Failure(2, format!(
                "Couldn't write file {} because : The output file is not writeable.", absolute.display()
            )));
        }
    }
    Ok(())
}

pub(crate) fn validateIntervals<T: Locatable>(
    intervals: &[T],
    contigs: &HashMap<String, (i32, i32)>,
    trace: bool,
) -> HtsResult<()> {
    #[cfg(feature = "jvm-free")]
    let failure = |message: &str, _line| {
        let _ = trace;
        illegalArgument(message)
    };
    #[cfg(feature = "htsjdk-jni")]
    let failure = |message: &str, line| {
        let e = illegalArgument(message);
        if trace {
            crate::java_stack_trace::Site::new("org.broadinstitute.hellbender.tools.copynumber.arguments.CopyNumberArgumentValidationUtils","validateIntervals","CopyNumberArgumentValidationUtils.java",line).native(e)
        } else {
            e
        }
    };
    if intervals.iter().any(|i| {
        let Some(&(index, length)) = i.getContig().and_then(|name| contigs.get(name)) else { return true };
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
