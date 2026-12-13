//! DepthEvidenceCodec.readActualHeader and decode.
#![allow(non_snake_case)]
use crate::feature_codec::{illegal, parseUnsignedInt, Feature};
use crate::index_lines::Lines;
use crate::reference_types::{Failure, HtsResult};
use jni::JNIEnv;
pub(crate) fn readActualHeader(env: &mut JNIEnv, lines: &mut Lines) -> HtsResult<()> {
    let row = lines.take(env)?.ok_or_else(|| {
        Failure(
            2,
            "Bad input: Depth evidence file did not have a header line".to_owned(),
        )
    })?;
    let n = row.split('\t').count();
    if n < 3 {
        return Err(Failure(
            3,
            format!("java.lang.IllegalArgumentException: fromIndex(3) > toIndex({n})"),
        ));
    }
    Ok(())
}
pub(crate) fn decode(env: &mut JNIEnv, line: &str) -> HtsResult<Option<Feature>> {
    if line.starts_with("#Chr") {
        return Ok(None);
    }
    let t: Vec<_> = line.split('\t').collect();
    if t.len() < 3 {
        return Err(illegal(format!(
            "Expected at least 3 columns but found {}",
            t.len()
        )));
    }
    let start = parseUnsignedInt(env, t[1])?.wrapping_add(1);
    let end = parseUnsignedInt(env, t[2])?;
    for n in &t[3..] {
        parseUnsignedInt(env, n)?;
    }
    Ok(Some(Feature::new(t[0], start, end)))
}
