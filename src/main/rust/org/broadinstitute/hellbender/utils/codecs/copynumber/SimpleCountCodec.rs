//! SimpleCountCodec.readActualHeader and decode. The original HTSJDK parser
//! validates the SAM header before MetadataUtils.readSampleName is applied.
use crate::{
    failure::{Failure, HtsResult},
    feature_codec::{illegal, parseInt, Feature},
    simple_interval::SimpleInterval,
};
const COLUMNS: &str = "CONTIG\tSTART\tEND\tCOUNT";

pub(crate) fn encode(count: &crate::simple_count::SimpleCount, line: &mut String) {
    use std::fmt::Write;
    let _ = write!(line, "{}\t{}\t{}\t{}", count.getContig(), count.getStart(), count.getEnd(), count.getCount());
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

pub(crate) fn readActualHeaderNative(
    source: &mut dyn ruhtsjdk::htsjdk::tribble::readers::LineIterator,
) -> HtsResult<()> {
    readSampleHeader(source).map(|_| ())
}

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

pub(crate) fn decode(line: &str) -> HtsResult<Option<Feature>> {
    let Some((span, count)) = decode_fields(line)? else { return Ok(None); };
    // Indexing does not construct a SimpleCount, so perform its validation here.
    if count < 0 {
        return Err(illegal(format!("Can't construct SimpleCount with negative count at {span}.")));
    }
    Ok(Some(span.into()))
}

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
