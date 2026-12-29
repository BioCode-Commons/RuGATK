//! Labels and empty histogram construction shared by the metrics reader and writer.
#![allow(non_snake_case)]
use crate::{
    f1r2_filter_constants::{BIN_NAME, FIELD_SEPARATOR, MIDDLE_INDEX},
    failure::{Failure, HtsResult},
    nucleotide::Nucleotide,
    read_orientation::ReadOrientation,
};
use ruhtsjdk::htsjdk::samtools::util::Histogram;

pub fn createAltHistogram(
    context: &str, alt: Nucleotide, orientation: ReadOrientation, maxDepth: i32,
) -> Histogram<i32> {
    let mut histogram = Histogram::withLabels(BIN_NAME, tripletToLabel(context, alt, orientation));
    histogram.prefillBins(1..=maxDepth);
    histogram
}

pub fn createRefHistogram(context: &str, maxDepth: i32) -> Histogram<i32> {
    let mut histogram = Histogram::withLabels(BIN_NAME, context);
    histogram.prefillBins(1..=maxDepth);
    histogram
}

fn parseBase(value: &str) -> HtsResult<Nucleotide> {
    // Enum.valueOf accepts only the exact constant name. decode also
    // accepts aliases, so check the canonical spelling before returning.
    if let [byte] = value.as_bytes() {
        let base = Nucleotide::decode(*byte);
        if base.encodeAsByte() == *byte {
            return Ok(base);
        }
    }
    Err(Failure(3, format!(
        "java.lang.IllegalArgumentException: No enum constant org.broadinstitute.hellbender.utils.Nucleotide.{value}"
    )))
}

pub fn labelToTriplet(label: &str) -> HtsResult<(&str, Nucleotide, ReadOrientation)> {
    // String.split with an implicit zero limit discards trailing empty fields.
    let mut parts = label.trim_end_matches(FIELD_SEPARATOR).split(FIELD_SEPARATOR);
    let (Some(context), Some(alt), Some(name), None) =
        (parts.next(), parts.next(), parts.next(), parts.next())
    else {
        return Err(Failure(3, format!("java.lang.IllegalStateException: Invalid label: {label}")));
    };
    let alt = parseBase(alt)?;
    let orientation = match name {
        "F1R2" => ReadOrientation::F1R2,
        "F2R1" => ReadOrientation::F2R1,
        _ => return Err(Failure(3, format!(
            "java.lang.IllegalArgumentException: No enum constant org.broadinstitute.hellbender.tools.walkers.readorientation.ReadOrientation.{name}"
        ))),
    };
    Ok((context, alt, orientation))
}

pub fn tripletToLabel(context: &str, alt: Nucleotide, orientation: ReadOrientation) -> String {
    format!("{context}{FIELD_SEPARATOR}{}{FIELD_SEPARATOR}{orientation:?}", alt.encodeAsString())
}

pub fn getMiddleBase(context: &str) -> HtsResult<Nucleotide> {
    if context.is_ascii() {
        if let Some(field) = context.get(MIDDLE_INDEX..MIDDLE_INDEX + 1) {
            return parseBase(field);
        }
    }
    // Match String.substring's UTF-16 indices for non-ASCII labels.
    let mut units = context.encode_utf16();
    let Some(unit) = units.nth(MIDDLE_INDEX) else {
        return Err(Failure(3, format!(
            "java.lang.StringIndexOutOfBoundsException: begin {MIDDLE_INDEX}, end {}, length {}", MIDDLE_INDEX + 1, context.encode_utf16().count()
        )));
    };
    // A lone surrogate is written as '?' in the original UTF-8 diagnostic.
    let mut bytes = [0; 4];
    parseBase(char::from_u32(unit.into()).unwrap_or('?').encode_utf8(&mut bytes))
}
