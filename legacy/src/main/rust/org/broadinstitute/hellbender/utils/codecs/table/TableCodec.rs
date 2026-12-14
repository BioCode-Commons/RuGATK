//! TableCodec.readActualHeader and default (HEADER) TableCodec.decode.
#![allow(non_snake_case)]
use crate::{
    feature_codec::{illegal, Feature},
    index_lines::Lines,
    reference_types::{Failure, HtsResult},
    simple_interval::SimpleInterval,
};
use jni::JNIEnv;
pub(crate) fn readActualHeader(env: &mut JNIEnv, lines: &mut Lines) -> HtsResult<()> {
    while let Some(row) = lines.peek() {
        if row.starts_with("HEADER") {
            lines.take(env)?;
            return Ok(());
        }
        if !row.starts_with('#') {
            return Err(Failure(
                2,
                "Unknown file is malformed: TableCodec file does not have a header".to_owned(),
            ));
        }
        lines.take(env)?;
    }
    Ok(())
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
