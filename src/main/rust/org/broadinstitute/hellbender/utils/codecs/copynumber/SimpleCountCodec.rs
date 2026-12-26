//! SimpleCountCodec.readActualHeader and decode. The original HTSJDK parser
//! validates the SAM header before MetadataUtils.readSampleName is applied.
#![allow(non_snake_case)]
#[cfg(feature = "htsjdk-jni")]
use crate::index_lines::Lines;
use crate::{
    failure::{Failure, HtsResult},
    feature_codec::{illegal, parseInt, Feature},
    simple_interval::SimpleInterval,
};
#[cfg(feature = "htsjdk-jni")]
use jni::{
    objects::{JObject, JString},
    JNIEnv,
};
const COLUMNS: &str = "CONTIG\tSTART\tEND\tCOUNT";

#[cfg(feature = "jvm-free")]
pub(crate) fn encode(count: &crate::simple_count::SimpleCount, line: &mut String) {
    use std::fmt::Write;
    let _ = write!(line, "{}\t{}\t{}\t{}", count.getContig(), count.getStart(), count.getEnd(), count.getCount());
}
#[cfg(feature = "htsjdk-jni")]
pub(crate) fn samHeader<'j>(env: &mut JNIEnv<'j>, lines: &[String]) -> HtsResult<JObject<'j>> {
    let s = env.new_string(lines.join("\n"))?;
    let reader = env
        .call_static_method(
            "htsjdk/samtools/util/BufferedLineReader",
            "fromString",
            "(Ljava/lang/String;)Lhtsjdk/samtools/util/BufferedLineReader;",
            &[(&s).into()],
        )?
        .l()?;
    let parser = env.new_object("htsjdk/samtools/SAMTextHeaderCodec", "()V", &[])?;
    Ok(env
        .call_method(
            parser,
            "decode",
            "(Lhtsjdk/samtools/util/LineReader;Ljava/lang/String;)Lhtsjdk/samtools/SAMFileHeader;",
            &[(&reader).into(), (&JObject::null()).into()],
        )?
        .l()?)
}
fn readHeaderLines(mut next: impl FnMut() -> HtsResult<Option<String>>) -> HtsResult<Vec<String>> {
    let mut header = Vec::new();
    while let Some(row) = next()? {
        if row.starts_with('@') {
            header.push(row);
            continue;
        }
        if header.is_empty() {
            return Err(Failure(
                2,
                "Unknown file is malformed: SAM header lines must be at the beginning of the file."
                    .into(),
            ));
        }
        if !row.starts_with(COLUMNS) {
            return Err(Failure(
                2,
                "Unknown file is malformed: File does not have a column header.".into(),
            ));
        }
        break;
    }
    Ok(header)
}

#[cfg(feature = "jvm-free")]
pub(crate) fn readActualHeaderNative(
    source: &mut dyn ruhtsjdk::htsjdk::tribble::readers::LineIterator,
) -> HtsResult<()> {
    readSampleHeader(source).map(|_| ())
}

#[cfg(feature = "jvm-free")]
pub(crate) fn readSampleHeader(
    source: &mut dyn ruhtsjdk::htsjdk::tribble::readers::LineIterator,
) -> HtsResult<(ruhtsjdk::htsjdk::samtools::SAMFileHeader, crate::simple_sample_metadata::SimpleSampleMetadata)> {
    use crate::variant_walker::native::user;
    use ruhtsjdk::htsjdk::samtools::{util::BufferedLineReader, SAMTextHeaderCodec};
    let lines = readHeaderLines(|| {
        if !source.hasNext().map_err(user)? {
            return Ok(None);
        }
        source.nextLine().map(Some).map_err(user)
    })?;
    let sam = lines.join("\n");
    let header = SAMTextHeaderCodec::new()
        .decode(&mut BufferedLineReader::fromString(&sam), None)
        .map_err(|e| Failure(3, format!("{}: {}", e.className(), e.getMessage())))?;
    // IndexFactory only needs the position following the header. Still check
    // the single-sample metadata before passing any record to the index.
    let sample = crate::simple_sample_metadata::SimpleSampleMetadata::fromHeader(&header)?;
    Ok((header, sample))
}

#[cfg(feature = "htsjdk-jni")]
pub(crate) fn readActualHeader(env: &mut JNIEnv, lines: &mut Lines) -> HtsResult<()> {
    let header = readHeaderLines(|| lines.take(env))?;
    let h = samHeader(env, &header)?;
    let groups = env
        .call_method(&h, "getReadGroups", "()Ljava/util/List;", &[])?
        .l()?;
    let n = env.call_method(&groups, "size", "()I", &[])?.i()?;
    if n == 0 {
        return Err(illegal(
            "The collection is empty: The input header does not contain any read groups.  Cannot determine a sample name.",
        ));
    }
    let mut names = Vec::new();
    for i in 0..n {
        let group = env
            .call_method(&groups, "get", "(I)Ljava/lang/Object;", &[i.into()])?
            .l()?;
        let s = env
            .call_method(&group, "getSample", "()Ljava/lang/String;", &[])?
            .l()?;
        let name = if s.is_null() {
            None
        } else {
            Some(String::from(env.get_string(&JString::from(s))?))
        };
        if !names.contains(&name) {
            names.push(name)
        }
    }
    if names.len() > 1 {
        return Err(illegal(format!(
            "The input header contains more than one unique sample name: {}",
            names
                .into_iter()
                .map(Option::unwrap_or_default)
                .collect::<Vec<_>>()
                .join(", ")
        )));
    }
    if names[0].is_none() {
        return Err(illegal("Null object is not allowed here."));
    }
    Ok(())
}
pub(crate) fn decode(line: &str) -> HtsResult<Option<Feature>> {
    let Some((span, count)) = decode_fields(line)? else { return Ok(None); };
    // Indexing does not construct a SimpleCount, so perform its validation here.
    if count < 0 {
        return Err(illegal(format!("Can't construct SimpleCount with negative count at {span}.")));
    }
    Ok(Some(span.into()))
}

#[cfg(feature = "jvm-free")]
pub(crate) fn decodeCount(line: &str) -> HtsResult<Option<crate::simple_count::SimpleCount>> {
    decode_fields(line)?.map(|(span, count)| crate::simple_count::SimpleCount::new(Some(span), count)).transpose()
}
fn decode_fields(line: &str) -> HtsResult<Option<(SimpleInterval, i32)>> {
    if line.starts_with('@') || line.starts_with(COLUMNS) {
        return Ok(None);
    }
    // String.split discards trailing empty fields. Preserve the left-to-right
    // access order, including on short rows with an earlier malformed integer.
    let mut values = line.trim_end_matches('\t').split('\t');
    let mut col = |i: usize| {
        values.next().ok_or_else(|| Failure(3, format!(
            "java.lang.ArrayIndexOutOfBoundsException: Index {i} out of bounds for length {i}"
        )))
    };
    let int = |s: &str| {
        parseInt(s).map_err(|_| {
            Failure(
                2,
                format!("Unknown file is malformed: Line = {line} is not formatted correctly."),
            )
        })
    };
    let span = SimpleInterval::new(Some(col(0)?), int(col(1)?)?, int(col(2)?)?)
        .map_err(|e| Failure(3, e.to_string()))?;
    let count = int(col(3)?)?;
    Ok(Some((span, count)))
}
