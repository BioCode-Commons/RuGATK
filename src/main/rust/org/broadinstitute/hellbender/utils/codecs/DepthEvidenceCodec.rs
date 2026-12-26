//! DepthEvidenceCodec.readActualHeader and decode.
#![allow(non_snake_case)]
use crate::failure::{Failure, HtsResult};
use crate::feature_codec::{illegal, parseUnsignedInt, Feature};
#[cfg(feature = "htsjdk-jni")]
use crate::index_lines::Lines;
#[cfg(feature = "htsjdk-jni")]
pub(crate) fn readActualHeader(env: &mut jni::JNIEnv, lines: &mut Lines) -> HtsResult<()> {
    validateHeader(lines.take(env)?.as_deref())
}
pub(crate) fn validateHeader(row: Option<&str>) -> HtsResult<()> {
    let row = row.ok_or_else(|| {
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
// Indexing and traversal use the same decoder. The former validates
// every count without allocating a vector it never consumes.
fn decode_fields(line: &str, mut accept: impl FnMut(i32)) -> HtsResult<Option<(&str, i32, i32)>> {
    if line.starts_with("#Chr") { return Ok(None); }
    let mut t = line.split('\t');
    let (Some(contig), Some(start), Some(end)) = (t.next(), t.next(), t.next()) else {
        return Err(illegal(format!("Expected at least 3 columns but found {}", line.split('\t').count())));
    };
    let start = parseUnsignedInt(start)?.wrapping_add(1);
    let end = parseUnsignedInt(end)?;
    for n in t { accept(parseUnsignedInt(n)?); }
    Ok(Some((contig, start, end)))
}
pub(crate) fn decode(line: &str) -> HtsResult<Option<Feature>> {
    Ok(decode_fields(line, |_| {})?.map(|(c, s, e)| Feature::new(c, s, e)))
}
#[cfg(feature = "jvm-free")]
pub(crate) mod native {
    use super::*;
    use crate::{depth_evidence::DepthEvidence, feature_output_stream::FeatureOutputStream, sv_features_header::SVFeaturesHeader};
    use ruhtsjdk::htsjdk::{samtools::SAMSequenceDictionary, tribble::index::tabix::TabixFormat};
    use std::{fmt::Write, path::Path};

    pub fn readActualHeader(line: Option<&str>) -> HtsResult<SVFeaturesHeader> {
        validateHeader(line)?;
        let samples = line.unwrap_or_default().split('\t').skip(3).map(str::to_owned).collect();
        Ok(SVFeaturesHeader::new("DepthEvidence", "unknown", None, samples))
    }
    pub fn decode(line: &str) -> HtsResult<Option<DepthEvidence>> {
        let mut counts = Vec::new();
        Ok(decode_fields(line, |n| counts.push(n))?.map(|(c, s, e)| DepthEvidence::new(c, s, e, counts)))
    }
    pub(crate) fn decodeInto(line: &str, feature: &mut DepthEvidence) -> HtsResult<bool> {
        let counts = feature.clearCounts();
        let Some((c, s, e)) = decode_fields(line, |n| counts.push(n))? else { return Ok(false); };
        feature.setInterval(c, s, e);
        Ok(true)
    }
    pub fn encode(ev: &DepthEvidence, line: &mut String) {
        let _ = write!(line, "{}\t{}\t{}", ev.getContig(), ev.getStart().wrapping_sub(1), ev.getEnd());
        for count in ev.getCounts() { let _ = write!(line, "\t{count}"); }
    }
    pub fn makeSink(path: &Path, dict: SAMSequenceDictionary, samples: &[String], level: i32)
        -> HtsResult<FeatureOutputStream<DepthEvidence>> {
        let format = TabixFormat::withColumns(TabixFormat::ZERO_BASED, 1, 2, 3, b'#' as u16, 1);
        let mut stream = FeatureOutputStream::new(path, format, encode, dict, level)?;
        let mut header = String::from("#Chr\tStart\tEnd");
        for s in samples { header.push('\t'); header.push_str(s); }
        stream.writeHeader(&header)?;
        Ok(stream)
    }
}
