//! Full SAMPileupCodec decoding for CheckPileup. Index creation still
//! uses the separate decodeLoc path, which only consumes two columns.
#![allow(non_snake_case)]
use crate::{
    base_utils::{baseIndexToSimpleBase, isNBase, simpleBaseToBaseIndex},
    feature_codec::parseInt,
    sam_pileup_element::SAMPileupElement,
    sam_pileup_feature::SAMPileupFeature,
};
use ruhtsjdk::htsjdk::{
    samtools::{util::IOUtil, SAMUtils},
    tribble::{
        index::tabix::TabixFormat,
        readers::{AsciiLineReaderIterator, LineIterator, LineIteratorImpl, SynchronousLineReader},
        AsciiFeatureCodec, FeatureCodec, TribbleException,
    },
};
use std::io::{self, Read};

pub(crate) struct SAMPileupCodec;

impl FeatureCodec for SAMPileupCodec {
    type Record = SAMPileupFeature;
    type Header = ();
    type Source<R: Read> = LineIteratorImpl<SynchronousLineReader<R>>;
    type IndexableSource<R: Read> = AsciiLineReaderIterator<R>;

    fn getFeatureType(&self) -> &'static str {
        "org.broadinstitute.hellbender.utils.codecs.sampileup.SAMPileupFeature"
    }

    fn canDecode(&self, path: &str) -> bool {
        let plain = if IOUtil::hasBlockCompressedExtension(path) {
            path.rsplit_once('.').map_or(path, |(before, _)| before)
        } else {
            path
        };
        let lower = plain.to_ascii_lowercase();
        lower.ends_with(".pileup") || lower.ends_with(".mpileup")
    }

    fn getTabixFormat(&self) -> Result<TabixFormat, TribbleException> {
        Ok(TabixFormat::withColumns(TabixFormat::GENERIC_FLAGS, 1, 2, 0, b'#' as u16, 0))
    }
}

impl AsciiFeatureCodec for SAMPileupCodec {
    fn readActualHeader(&mut self, _source: &mut dyn LineIterator) -> io::Result<Option<()>> {
        Ok(None)
    }

    fn decodeLine(&mut self, line: &str) -> io::Result<Option<SAMPileupFeature>> {
        Self::decode(line).map(Some)
    }
}

fn malformed(message: impl Into<String>) -> io::Error {
    io::Error::new(io::ErrorKind::InvalidData, message.into())
}

impl SAMPileupCodec {
    fn parseInteger(value: &str, name: &str) -> io::Result<i32> {
        parseInt(value).map_err(|_| malformed(format!(
            "The SAM pileup line had unexpected {name}: {value}"
        )))
    }

    fn parseBase(base: u8, name: &str) -> io::Result<u8> {
        if isNBase(base) {
            return Ok(b'N');
        }
        let index = simpleBaseToBaseIndex(base);
        if index == -1 {
            return Err(malformed(format!(
                "The SAM pileup line had wrong base at {name}: {}", char::from(base)
            )));
        }
        Ok(baseIndexToSimpleBase(index))
    }

    fn parseBasesAndQuals(bases: &str, qualities: &str, reference: u8)
        -> io::Result<Vec<SAMPileupElement>>
    {
        let mut elements = Vec::with_capacity(qualities.len());
        let mut i = 0;
        let mut quals = qualities.bytes();
        let bytes = bases.as_bytes();
        while i < bytes.len() {
            let symbol = bytes[i];
            i += 1;
            let base = match symbol {
                b'$' => continue,
                b'^' => {
                    i += 1;
                    continue;
                }
                b'.' | b',' => reference,
                b'*' => b'D',
                b'+' | b'-' => {
                    let start = i;
                    while i < bytes.len() && bytes[i].is_ascii_digit() {
                        i += 1;
                    }
                    if start == i {
                        return Err(malformed(
                            "The SAM pileup line has an indel marker (+/-) without length"
                        ));
                    }
                    i += Self::parseInteger(&bases[start..i], "indel-length")? as usize;
                    continue;
                }
                value => Self::parseBase(value, "reads String")?,
            };
            let q = quals.next().ok_or_else(|| malformed(
                "Malformed SAM pileup: Different number of bases and qualities found."
            ))?;
            let phred = SAMUtils::fastqToPhredChar(char::from(q))
                .map_err(|e| malformed(e.to_string()))?;
            elements.push(SAMPileupElement::new(base, phred as u8));
        }
        if i != bytes.len() || quals.next().is_some() {
            return Err(malformed(
                "Not all bases/qualities have been parsed because of a malformed line"
            ));
        }
        Ok(elements)
    }

    fn decode(line: &str) -> io::Result<SAMPileupFeature> {
        // Java SPLIT_PATTERN treats each tab and each run of spaces as
        // one separator. Preserve empty fields between adjacent tabs.
        let mut tokens = [""; 6];
        let mut count = 0;
        let mut rest = line.trim_matches(|c| c <= ' ');
        while count < tokens.len() {
            let split = rest.find(['\t', ' ']);
            let pos = split.unwrap_or(rest.len());
            tokens[count] = &rest[..pos];
            count += 1;
            if split.is_none() {
                rest = "";
                break;
            }
            rest = if rest.as_bytes()[pos] == b'\t' {
                &rest[pos + 1..]
            } else {
                rest[pos..].trim_start_matches(' ')
            };
        }
        if count < 4 || !rest.is_empty() {
            return Err(malformed(format!(
                "The SAM pileup line didn't have the expected number of columns (4-6): {line}. Note that this codes is only valid for single-sample pileups"
            )));
        }
        let position = Self::parseInteger(tokens[1], "position")?;
        if tokens[2].len() != 1 {
            return Err(malformed(format!(
                "The SAM pileup line had unexpected base at reference: {}", tokens[2]
            )));
        }
        let reference = Self::parseBase(tokens[2].as_bytes()[0], "reference")?;
        let coverage = Self::parseInteger(tokens[3], "coverage")?;
        let elements = if coverage == 0 {
            Vec::new()
        } else {
            Self::parseBasesAndQuals(tokens[4], tokens[5], reference)?
        };
        if elements.len() as i32 != coverage {
            return Err(malformed(format!(
                "THe SAM pileup line didn't have the same number of elements as the expected coverage: {coverage}"
            )));
        }
        Ok(SAMPileupFeature::new(tokens[0], position, reference, elements))
    }
}
