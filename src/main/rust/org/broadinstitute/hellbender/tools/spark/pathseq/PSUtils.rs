//! Generic list parsing, log text and local file-size arithmetic only.
#![allow(non_snake_case)]
use crate::{
    failure::{Failure, HtsResult},
    reads_spark_source::ReadsSparkSource,
    variant_walker::native::user,
};
use ruhtsjdk::htsjdk::io::{HtsPath, IOPath};
use rupicard_jdk::java::lang::j_str::{JStr, JavaValueOf};
use std::{fs, io, path::Path};

/// String.split(",") uses limit zero. Keep interior empty elements and
/// operate on Java char units, including an unpaired surrogate if present.
pub fn parseCommaDelimitedArgList(arg: Option<&JStr>) -> Vec<JStr> {
    const COMMA: u16 = b',' as u16;
    let Some(arg) = arg else { return Vec::new() };
    let units = arg.as_units();
    let Some(last) = units.iter().rposition(|&c| c != COMMA) else {
        return Vec::new();
    };
    units[..=last].split(|&c| c == COMMA).map(JStr::from_slice).collect()
}

/// The caller provides the ordered collection and the logging sink.
/// JavaValueOf also handles nullable entries (Option<T>).
pub fn logItemizedWarning<T: JavaValueOf>(
    logger: Option<&mut dyn FnMut(&JStr)>,
    items: Option<&[T]>,
    warning: Option<&JStr>,
) -> HtsResult<()> {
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

pub fn pathseqGetRecommendedNumReducers(
    inputPath: Option<&str>,
    numReducers: i32,
    targetPartitionSize: i32,
) -> HtsResult<i32> {
    if numReducers != 0 {
        return Ok(numReducers);
    }
    let input = HtsPath::fromNullable(inputPath)
        .map_err(|e| Failure(3, format!("{}: {}", e.className(), e.getMessage())))?;
    let bytes = dirSize(&input)?;
    if targetPartitionSize == 0 {
        return Err(Failure(3, "java.lang.ArithmeticException: / by zero".into()));
    }
    // Java divides as long, narrows to int and only then adds one.
    Ok((bytes.wrapping_div(i64::from(targetPartitionSize)) as i32).wrapping_add(1))
}

// Local BucketUtils.dirSize. Hadoop lists direct files, omitting its own
// checksum sidecars. The encoded URI is passed through Hadoop Path(String).
fn dirSize(input: &HtsPath) -> HtsResult<i64> {
    let uri = input.getURIString();
    if !uri.starts_with("file:/") || uri.strip_prefix("file://").is_some_and(|s| !s.starts_with('/')) {
        return Err(Failure(69, "Only local files and directories are supported for sizing.".into()));
    }
    let path = ReadsSparkSource::hadoopLocalPath(uri);
    let failed = |path: &Path, err: io::Error| {
        let reason = if err.kind() == io::ErrorKind::NotFound {
            format!("File file:{} does not exist", path.display())
        } else {
            err.to_string()
        };
        user(format!(
            "Failed to determine total input size of {}\n Caused by:{reason}",
            input.getRawInputString(),
        ))
    };
    let status = path.metadata().map_err(|e| failed(path, e))?;
    if !status.is_dir() {
        return Ok(status.len() as i64);
    }
    let mut size = 0i64;
    for entry in fs::read_dir(path).map_err(|e| failed(path, e))? {
        let entry = entry.map_err(|e| failed(path, e))?;
        let name = entry.file_name();
        let name = name.as_encoded_bytes();
        if name.starts_with(b".") && name.ends_with(b".crc") {
            continue;
        }
        let child = entry.path();
        let status = child.metadata().map_err(|e| failed(&child, e))?;
        if status.is_file() {
            size = size.wrapping_add(status.len() as i64);
        }
    }
    Ok(size)
}
