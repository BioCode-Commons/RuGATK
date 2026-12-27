#![allow(non_snake_case)]
//! RefSeqCodec.decodeLoc(LineIterator). Indexing does not call RefSeqCodec.decode(String).
#![allow(non_snake_case)]
use crate::{
    failure::{Failure, HtsResult},
    simple_interval::SimpleInterval,
};
pub(crate) fn decodeLoc(line: &str, path: &str) -> HtsResult<Option<SimpleInterval>> {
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
    let parse = |value: &str| {
        crate::feature_codec::parseInt(value).map_err(|_| {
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

#[path = "RefSeqFeature.rs"]
mod feature;
#[path = "RefSeqTranscript.rs"]
mod transcript;
use crate::feature_codec::parseInt;
pub use feature::RefSeqFeature;
pub use transcript::RefSeqTranscript;

#[derive(Default)]
pub struct RefSeqCodec {
    zero_coding_length_user_warned: bool,
}

fn split(line: &str, sep: char) -> Vec<&str> {
    let trimmed = line.trim_end_matches(sep);
    if trimmed.is_empty() && !line.is_empty() {
        Vec::new()
    } else {
        trimmed.split(sep).collect()
    }
}

fn malformed(message: String) -> Failure {
    Failure(2, format!("Unknown file is malformed: {message}"))
}

// Integer.decode accepts the decimal, octal and hex prefixes. Decimal
// frames use the same Java-compatible parser as decodeLoc.
fn decodeFrame(raw: &str) -> HtsResult<i32> {
    let digits = raw.strip_prefix(['+', '-']).unwrap_or(raw);
    let (s, base) = if let Some(rest) = digits
        .strip_prefix("0x")
        .or_else(|| digits.strip_prefix("0X"))
        .or_else(|| digits.strip_prefix('#'))
    {
        (rest, 16)
    } else if digits.len() > 1 && digits.starts_with('0') {
        (&digits[1..], 8)
    } else {
        return parseInt(raw);
    };
    if s.starts_with(['+', '-']) {
        return Err(Failure(
            3,
            "java.lang.NumberFormatException: Sign character in wrong position".into(),
        ));
    }
    let mut n = 0i64;
    let err = || {
        Failure(
            3,
            format!(
                "java.lang.NumberFormatException: For input string: \"{s}\" under radix {base}"
            ),
        )
    };
    if s.is_empty() {
        return Err(err());
    }
    for c in s.chars() {
        let d = c.to_digit(base).ok_or_else(err)?;
        n = n * i64::from(base) + i64::from(d);
        if n > 2147483648 {
            return Err(err());
        }
    }
    i32::try_from(if raw.starts_with('-') { -n } else { n }).map_err(|_| err())
}

impl RefSeqCodec {
    /// The warning is routed by the caller, once per codec instance.
    pub fn decode(
        &mut self,
        line: &str,
        warn: impl FnOnce(&str),
    ) -> HtsResult<Option<RefSeqFeature>> {
        if line.starts_with('#') {
            return Ok(None);
        }
        let fields = split(line, '\t');
        if fields.len() < 16 {
            return Err(Failure(3, format!("htsjdk.tribble.TribbleException: RefSeq (decode) : Unable to parse line -> {line}, we expected at least 16 columns, we saw {}", fields.len())));
        }
        let interval = |a, b| {
            SimpleInterval::new(Some(fields[2]), a, b).map_err(|e| Failure(3, e.to_string()))
        };
        let tx = interval(parseInt(fields[4])?.wrapping_add(1), parseInt(fields[5])?)?;
        let strand = match fields[3] {
            "+" => 1,
            "-" => -1,
            s => {
                return Err(malformed(format!(
                    "Expected strand symbol (+/-), found: {s} for line={line}"
                )))
            }
        };
        let a = parseInt(fields[6])?.wrapping_add(1);
        let b = parseInt(fields[7])?;
        if a > b {
            if !self.zero_coding_length_user_warned {
                warn("RefSeq file contains transcripts with zero coding length. Such transcripts will be ignored (this warning is printed only once)");
                self.zero_coding_length_user_warned = true;
            }
            return Ok(None);
        }
        let coding = interval(a, b)?;
        let starts = split(fields[9], ',');
        let stops = split(fields[10], ',');
        let frames = split(fields[15], ',');
        if starts.len() != stops.len() {
            return Err(malformed(format!("Data format error: numbers of exon start and stop positions differ for line={line}")));
        }
        if starts.len() != frames.len() {
            return Err(malformed(format!(
                "Data format error: numbers of exons and exon frameshifts differ for line={line}"
            )));
        }
        let mut exons = Vec::with_capacity(starts.len());
        let mut exon_frames = Vec::with_capacity(starts.len());
        for i in 0..starts.len() {
            exons.push(interval(
                parseInt(starts[i])?.wrapping_add(1),
                parseInt(stops[i])?,
            )?);
            exon_frames.push(decodeFrame(frames[i])?);
        }
        Ok(Some(RefSeqFeature {
            transcript_id: fields[1].into(),
            strand,
            transcript_interval: tx,
            transcript_coding_interval: coding,
            exons,
            gene_name: fields[12].into(),
            exon_frames,
        }))
    }
}
