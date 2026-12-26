//! TableCodec.readActualHeader and default (HEADER) TableCodec.decode.
#![allow(non_snake_case)]
use crate::{
    failure::{Failure, HtsResult},
    feature_codec::{illegal, Feature},
    simple_interval::SimpleInterval,
};
#[cfg(feature = "htsjdk-jni")]
pub(crate) fn readActualHeader(
    env: &mut jni::JNIEnv,
    lines: &mut crate::index_lines::Lines,
) -> HtsResult<()> {
    while let Some(row) = lines.peek() {
        let header = isHeader(row)?;
        lines.take(env)?;
        if header {
            return Ok(());
        }
    }
    Ok(())
}
pub(crate) fn isHeader(row: &str) -> HtsResult<bool> {
    if row.starts_with("HEADER") {
        return Ok(true);
    }
    if row.starts_with('#') {
        return Ok(false);
    }
    Err(Failure(
        2,
        "Unknown file is malformed: TableCodec file does not have a header".to_owned(),
    ))
}
pub(crate) fn decode(line: &str) -> HtsResult<Option<Feature>> {
    if line.starts_with("HEADER") || line.starts_with('#') || line.starts_with("track") {
        return Ok(None);
    }
    if !line.is_empty() && line.bytes().all(|b| b.is_ascii_whitespace()) {
        return Err(illegal(format!(
            "TableCodec line = {line} is not a valid table format"
        )));
    }
    let token = line
        .split(|c: char| c.is_ascii_whitespace())
        .next()
        .unwrap_or("");
    let interval = SimpleInterval::parse(Some(token)).map_err(|e| {
        if e.class
            .starts_with("org.broadinstitute.hellbender.exceptions.UserException")
        {
            Failure(2, e.message)
        } else {
            Failure(3, e.to_string())
        }
    })?;
    Ok(Some(interval.into()))
}
