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
    if !line.is_empty() && line.chars().all(whitespace) {
        return Err(illegal(format!(
            "TableCodec line = {line} is not a valid table format"
        )));
    }
    let token = line.split(whitespace).next().unwrap_or("");
    Ok(Some(location(token)?.into()))
}
fn location(token: &str) -> HtsResult<SimpleInterval> {
    SimpleInterval::parse(Some(token)).map_err(|e| {
        if e.class
            .starts_with("org.broadinstitute.hellbender.exceptions.UserException")
        {
            Failure(2, e.message)
        } else {
            Failure(3, e.to_string())
        }
    })
}

#[path = "TableFeature.rs"]
mod feature;
pub use feature::TableFeature;

/// Full TableCodec decoding for data consumers. The index path above
/// projects just the coordinate and does not materialize value columns.
pub struct TableCodec {
    headerDelimiter: Option<String>,
    header: Vec<String>,
    havePassedHeader: bool,
}
impl Default for TableCodec {
    fn default() -> Self {
        Self {
            headerDelimiter: Some("HEADER".into()),
            header: Vec::new(),
            havePassedHeader: false,
        }
    }
}
fn whitespace(c: char) -> bool {
    c.is_ascii_whitespace() || c == '\x0b'
}
fn split(line: &str) -> Vec<&str> {
    if line.is_empty() {
        return vec![""];
    }
    let mut cols: Vec<_> = line.split(whitespace).filter(|t| !t.is_empty()).collect();
    if !cols.is_empty() && line.starts_with(whitespace) {
        cols.insert(0, "")
    }
    cols
}
impl TableCodec {
    pub fn new(delimiter: Option<&str>) -> HtsResult<Self> {
        if delimiter == Some("") {
            return Err(Failure(3,"org.broadinstitute.hellbender.exceptions.GATKException: HeaderLineDelimiter must either be a valid delimiter or null".into()));
        }
        Ok(Self {
            headerDelimiter: delimiter.map(str::to_owned),
            header: Vec::new(),
            havePassedHeader: false,
        })
    }
    pub fn decode<'a>(&'a mut self, line: &'a str) -> HtsResult<Option<TableFeature<'a>>> {
        if self
            .headerDelimiter
            .as_ref()
            .map_or(!self.havePassedHeader, |h| line.starts_with(h))
            || line.starts_with('#')
            || line.starts_with("track")
        {
            self.havePassedHeader = true;
            return Ok(None);
        }
        let values = split(line);
        let field = values.first().ok_or_else(|| {
            illegal(format!(
                "TableCodec line = {line} is not a valid table format"
            ))
        })?;
        Ok(Some(TableFeature::new(
            location(field)?,
            values,
            &self.header,
        )))
    }
    pub fn readActualHeader<'a>(
        &'a mut self,
        input: &mut std::iter::Peekable<impl Iterator<Item = String>>,
    ) -> HtsResult<&'a [String]> {
        while let Some(line) = input.peek() {
            if self
                .headerDelimiter
                .as_ref()
                .is_none_or(|h| line.starts_with(h))
            {
                let line = input.next().expect("peeked header");
                if !self.header.is_empty() {
                    return Err(Failure(2,format!("Unknown file is malformed: Input table file seems to have two header lines.  The second is = {line}")));
                }
                self.header = split(&line).into_iter().map(str::to_owned).collect();
                break;
            }
            if !line.starts_with('#') {
                return Err(Failure(
                    2,
                    "Unknown file is malformed: TableCodec file does not have a header".into(),
                ));
            }
            input.next();
        }
        Ok(&self.header)
    }
}
