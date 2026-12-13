//! RefSeqCodec.decodeLoc(LineIterator). Indexing does not call RefSeqCodec.decode(String).
#![allow(non_snake_case)]
use crate::{
    reference_types::{Failure, HtsResult},
    simple_interval::SimpleInterval,
};
pub(crate) fn decodeLoc(
    env: &mut jni::JNIEnv,
    line: &str,
    path: &str,
) -> HtsResult<Option<SimpleInterval>> {
    if line.starts_with('#') {
        return Ok(None);
    }
    let body = line.trim_end_matches('\t');
    let fields: Vec<_> = if body.is_empty() && !line.is_empty() {
        Vec::new()
    } else {
        body.split('\t').collect()
    };
    if fields.len() < 16 {
        return Err(Failure(2,format!("Error while trying to create index for {path}. Error was: htsjdk.tribble.TribbleException: RefSeq (decodeLoc) : Unable to parse line -> {line}, we expected at least 16 columns, we saw {}",fields.len())));
    }
    let mut parse = |value: &str| {
        crate::feature_codec::parseInt(env, value).map_err(|_| {
            Failure(
                2,
                format!("Unknown file is malformed: Could not parse location from line: {line}"),
            )
        })
    };
    let interval = SimpleInterval::new(
        Some(fields[2]),
        parse(fields[4])?.wrapping_add(1),
        parse(fields[5])?,
    )
    .map_err(|e| Failure(3, e.to_string()))?;
    Ok(Some(interval))
}
