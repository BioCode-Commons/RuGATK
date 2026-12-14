//! SimpleCountCodec.readActualHeader and decode. The original HTSJDK parser
//! validates the SAM header before MetadataUtils.readSampleName is applied.
#![allow(non_snake_case)]
use crate::{
    feature_codec::{illegal, parseInt, Feature},
    index_lines::Lines,
    reference_types::{Failure, HtsResult},
    simple_interval::SimpleInterval,
};
use jni::{
    objects::{JObject, JString},
    JNIEnv,
};
const COLUMNS: &str = "CONTIG\tSTART\tEND\tCOUNT";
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
pub(crate) fn readActualHeader(env: &mut JNIEnv, lines: &mut Lines) -> HtsResult<()> {
    let mut header = Vec::new();
    while let Some(row) = lines.peek() {
        if row.starts_with('@') {
            header.push(lines.take(env)?.unwrap());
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
        lines.take(env)?;
        break;
    }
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
pub(crate) fn decode(env: &mut JNIEnv, line: &str) -> HtsResult<Option<Feature>> {
    if line.starts_with('@') || line.starts_with(COLUMNS) {
        return Ok(None);
    }
    let values: Vec<_> = line.trim_end_matches('\t').split('\t').collect();
    let col = |i: usize| {
        values.get(i).copied().ok_or_else(||Failure(3,format!("java.lang.ArrayIndexOutOfBoundsException: Index {i} out of bounds for length {}",values.len())))
    };
    let mut int = |s: &str| {
        parseInt(env, s).map_err(|_| {
            Failure(
                2,
                format!("Unknown file is malformed: Line = {line} is not formatted correctly."),
            )
        })
    };
    let span = SimpleInterval::new(Some(col(0)?), int(col(1)?)?, int(col(2)?)?)
        .map_err(|e| Failure(3, e.to_string()))?;
    if int(col(3)?)? < 0 {
        return Err(illegal(format!(
            "Can't construct SimpleCount with negative count at {}:{}-{}.",
            span.getContig(),
            span.getStart(),
            span.getEnd()
        )));
    }
    Ok(Some(span.into()))
}
