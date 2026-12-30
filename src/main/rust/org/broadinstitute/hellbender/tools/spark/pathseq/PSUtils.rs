//! Native PathSeq string, mask and list helpers.
#![allow(non_snake_case)]

use crate::failure::Failure;
use rupicard_jdk::java::lang::j_str::{JStr, JavaValueOf};

/// Number of aligned matches minus deletions, using the aligner's NM count.
pub fn getMatchesLessDeletions(
    cigar: Option<&ruhtsjdk::htsjdk::samtools::Cigar>,
    nmTagValue: i32,
    warn: &mut impl FnMut(&str),
) -> crate::failure::HtsResult<i32> {
    use ruhtsjdk::htsjdk::samtools::CigarOperator;
    let cigar = cigar.ok_or_else(|| Failure(3,
        "java.lang.IllegalArgumentException: Cannot get match score for null cigar".into()))?;
    if nmTagValue < 0 { return Err(Failure(3,
        "java.lang.IllegalArgumentException: NM tag value cannot be negative".into())); }
    let (mut aligned, mut deletions, mut insertions) = (0i32, 0i32, 0i32);
    for element in cigar.getCigarElements() {
        let op = element.getOperator(); let length = element.getLength();
        if op.isAlignment() { aligned = aligned.wrapping_add(length); }
        else if op == CigarOperator::D { deletions = deletions.wrapping_add(length); }
        else if op == CigarOperator::I { insertions = insertions.wrapping_add(length); }
    }
    let substitutions = nmTagValue.wrapping_sub(deletions).wrapping_sub(insertions);
    let matches = aligned.wrapping_sub(substitutions);
    if substitutions < 0 {
        warn("Invalid arguments passed to getMatchesLessDeletions(): NM tag value was less than the number of insertions and deletions combined. Returning 0.");
        return Ok(0);
    }
    if matches < 0 {
        warn("Invalid arguments passed to getMatchesLessDeletions(): Combined number of matches and mismatches was less than the number of substitutions. Returning 0.");
        return Ok(0);
    }
    Ok(matches.wrapping_sub(deletions))
}

/// Like String.split(",") with a zero limit, discard trailing empty
/// fields while retaining leading and interior ones. Null and empty
/// arguments both denote an empty list.
pub fn parseCommaDelimitedArgList(arg: Option<&JStr>) -> Vec<JStr> {
    const COMMA: u16 = b',' as u16;
    let Some(arg) = arg else { return Vec::new() };
    let units = arg.as_units();
    let Some(last) = units.iter().rposition(|&c| c != COMMA) else {
        return Vec::new();
    };
    units[..=last].split(|&c| c == COMMA).map(JStr::from_slice).collect()
}

pub fn parseMask(arg: Option<&JStr>, kSize: i32) -> Result<Vec<i8>, Failure> {
    use rupicard_jdk::java::lang::integer::parseInt;
    parseCommaDelimitedArgList(arg).iter().map(|value| {
        let index = parseInt(value).map_err(|e| Failure(3, e.to_string()))? as i8;
        if index < 0 || i32::from(index) >= kSize {
            return Err(Failure(3, format!("java.lang.IllegalArgumentException: Invalid kmer mask index: {value}")));
        }
        Ok(index)
    }).collect()
}

/// Emit one warning in collection order. Use Option<T> for nullable items.
/// An empty collection never invokes or requires the logging callback.
pub fn logItemizedWarning<T: JavaValueOf>(
    logger: Option<&mut dyn FnMut(&JStr)>,
    items: Option<&[T]>,
    warning: Option<&JStr>,
) -> Result<(), Failure> {
    let items = items.ok_or_else(|| Failure(
        3,
        r#"java.lang.NullPointerException: Cannot invoke "java.util.Collection.isEmpty()" because "items" is null"#.into(),
    ))?;
    let Some((first, rest)) = items.split_first() else { return Ok(()) };
    let mut message = JStr::new();
    message.push_value(&warning);
    message.push_str(" : ");
    message.push_value(first);
    for item in rest {
        message.push_str(", ");
        message.push_value(item);
    }
    let warn = logger.ok_or_else(|| Failure(
        3,
        r#"java.lang.NullPointerException: Cannot invoke "org.apache.logging.log4j.Logger.warn(String)" because "logger" is null"#.into(),
    ))?;
    warn(&message);
    Ok(())
}
