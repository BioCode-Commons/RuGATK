//! GencodeGtfFeature.create(String[], String) and the fields read during
//! gene validation and exon/transcript aggregation.
use crate::{
    failure::{Failure, HtsResult},
    simple_interval::SimpleInterval,
};
use crate::gencode_gtf_field_constants::*;
use std::collections::BTreeMap;
pub(super) fn malformed(message: impl std::fmt::Display) -> Failure {
    Failure(2, format!("Unknown file is malformed: {message}"))
}
pub(super) fn unexpected(value: &str) -> Failure {
    Failure(
        3,
        format!("java.lang.IllegalArgumentException: Unexpected value: {value}"),
    )
}
#[path = "GencodeGtfFeatureBaseData.rs"]
mod base_data;
use base_data::GencodeGtfFeatureBaseData;

pub(crate) struct GencodeGtfFeature {
    pub(crate) baseData: GencodeGtfFeatureBaseData,
}

impl std::ops::Deref for GencodeGtfFeature {
    type Target=GencodeGtfFeatureBaseData;
    fn deref(&self)->&Self::Target { &self.baseData }
}
#[derive(Clone, Copy, PartialEq)]
enum Retain {
    All,
    GeneAndTranscript,
    Gene,
    TranscriptKeys,
}

impl GencodeGtfFeature {
    pub fn create(line: &str, line_number: usize) -> HtsResult<Self> {
        Self::parse(line, line_number, Retain::All)
    }

    // During aggregation only gene and transcript fields are consumed.
    // Parse and validate every attribute even if the child is used solely
    // for its position and type. Diagnostics request the full child record.
    pub(super) fn createForGroup(line: &str, line_number: usize, keep_transcripts: bool) -> HtsResult<Self> {
        let retain = if keep_transcripts { Retain::GeneAndTranscript } else { Retain::Gene };
        Self::parse(line, line_number, retain)
    }

    /// Child rows are validated in full. For the indexed projection only
    /// the grouping key and the exon ordinal are subsequently accessed.
    #[cfg(feature = "jvm-free")]
    pub(crate) fn createForTranscript(line:&str,line_number:usize)->HtsResult<Self>{
        Self::parse(line, line_number, Retain::TranscriptKeys)
    }
    fn parse(line:&str,line_number:usize, mode: Retain)->HtsResult<Self>{
        use std::borrow::Cow;
        use rupicard_jdk::java::lang::{integer,j_str::JStr};
        let parse = |s:&str| s.parse::<i32>().or_else(|_|integer::parseInt(&JStr::from(s)));
        let fields: Vec<_> = line.split('\t').collect();
        if fields.len() != 9 {
            return Err(malformed(format!("Found an invalid number of columns in the given GTF file on line {line_number} - Given: {} Expected: 9 : {line}",fields.len())));
        }
        let kind = fields[2].to_ascii_lowercase();
        if !matches!(
            kind.as_str(),
            "gene"
                | "transcript"
                | "exon"
                | "cds"
                | "start_codon"
                | "stop_codon"
                | "utr"
                | "selenocysteine"
        ) {
            return Err(unexpected(fields[2]));
        }
        let integer = |s: &str| {
            parse(s)
                .map_err(|_| malformed("Cannot read integer value for start/end position!"))
        };
        let pos = SimpleInterval::new(Some(fields[0]), integer(fields[3])?, integer(fields[4])?)
            .map_err(|e| Failure(3, e.to_string()))?;
        if !matches!(fields[6], "+" | "-") {
            return Err(unexpected(fields[6]));
        }
        if !matches!(fields[7], "0" | "1" | "2" | ".") {
            return Err(unexpected(fields[7]));
        }
        let retain = mode == Retain::All || kind == "gene"
            || (mode != Retain::Gene && kind == "transcript");
        let keep_transcript_keys = mode == Retain::TranscriptKeys;
        let mut hasBasicTag = false;
        let mut attrs = BTreeMap::new();
        for attribute in fields[8].split(';') {
            let trimmed = attribute.trim_matches(|c: char| c <= ' ');
            if trimmed.is_empty() {
                continue;
            }
            let (key, value) = trimmed.split_once(' ').ok_or_else(|| {
                malformed(format!(
                    "Extraneous optional field data - not in a key/value pair: {attribute}"
                ))
            })?;
            let raw = value.trim_matches(|c: char| c <= ' ');
            let bare = raw.strip_prefix('"').and_then(|v| v.strip_suffix('"')).unwrap_or(raw);
            let mut value = if bare.contains('"') {
                Cow::Owned(raw.replace('"', ""))
            } else {
                Cow::Borrowed(bare)
            };
            if value.contains(' ') {
                return Err(Failure(
                    2,
                    format!("Expected a key/value pair but found several values {key}/{value}"),
                ));
            }
            if key == EXON_NUMBER {
                let number = parse(&value).map_err(|_| {
                    malformed(format!("Could not convert field value into integer: {value}"))
                })?;
                if retain || keep_transcript_keys {
                    value = Cow::Owned(number.to_string());
                }
            }
            if !retain && !(keep_transcript_keys && (key == "transcript_id" || key == EXON_NUMBER)) {
                continue;
            }
            let key = match key {
                GENE_BIOTYPE => GENE_TYPE,
                TRANSCRIPT_BIOTYPE => TRANSCRIPT_TYPE,
                v => v,
            };
            hasBasicTag |= key == GencodeOptionalFields::TAG && value == "basic";
            attrs.insert(key.to_owned(), value.into_owned());
        }
        Ok(Self {baseData: GencodeGtfFeatureBaseData {
            reverse: fields[6]=="-",
            order: line_number,
            pos,
            kind,
            source: if retain { fields[1].to_owned() } else { String::new() },
            attrs,
            hasBasicTag,
            line: if retain { line.to_owned() } else { String::new() },
        }})
    }
    fn key(name: &str) -> &str {
        match name {
            GENE_BIOTYPE => GENE_TYPE,
            TRANSCRIPT_BIOTYPE => TRANSCRIPT_TYPE,
            name => name,
        }
    }
    pub fn serializeToStringHelper(&self) -> String {
        let fields: Vec<_> = self.line.split('\t').collect();
        let kind = match self.kind.as_str() {
            "cds" => "CDS",
            "utr" => "UTR",
            "selenocysteine" => "Selenocysteine",
            v => v,
        };
        let columns = format!(
            "{}\t{}\t{}\t{}\t{}\t.\t{}\t{}\t",
            self.pos.getContig(),
            self.source,
            kind,
            self.pos.getStart(),
            self.pos.getEnd(),
            fields[6],
            fields[7]
        );
        let keys = [
            GENE_ID,
            TRANSCRIPT_ID,
            GENE_TYPE,
            GENE_STATUS,
            GENE_NAME,
            TRANSCRIPT_TYPE,
            TRANSCRIPT_STATUS,
            TRANSCRIPT_NAME,
            EXON_NUMBER,
            EXON_ID,
            LEVEL,
        ];
        let mut values = Vec::new();
        for key in keys {
            if let Some(value) = self.attrs.get(key) {
                match key {
                    EXON_NUMBER => {
                        let n = value.parse::<i32>().expect("validated exon number");
                        if n != -1 {
                            values.push(format!("{key} {n};"))
                        }
                    }
                    LEVEL => values.push(format!("{key} {value};")),
                    _ => values.push(format!("{key} \"{value}\";")),
                }
            }
        }
        for raw in fields[8].split(';') {
            if let Some((name, value)) = raw.trim_matches(|c: char| c <= ' ').split_once(' ') {
                if keys.contains(&Self::key(name)) {
                    continue;
                }
                let value = value.trim_matches(|c: char| c <= ' ').replace('"', "");
                if !value.is_empty() && value.bytes().all(|b| b.is_ascii_digit()) {
                    values.push(format!("{name} {value};"))
                } else {
                    values.push(format!("{name} \"{value}\";"))
                }
            }
        }
        format!("{columns}{}", values.join(" "))
            .trim_end()
            .to_owned()
    }
    pub fn valid_gene(&self, version: Option<i32>) -> bool {
        [GENE_ID, GENE_TYPE, GENE_NAME]
            .iter()
            .all(|k| self.attrs.contains_key(*k))
            && version.is_none_or(|v| {
                matches!(self.source.as_str(), "ENSEMBL" | "HAVANA")
                    && (v >= 26
                        || [GENE_STATUS, TRANSCRIPT_STATUS]
                            .iter()
                            .all(|k| self.attrs.contains_key(*k)))
                    && (v >= 21
                        || [TRANSCRIPT_ID, TRANSCRIPT_TYPE, TRANSCRIPT_NAME]
                            .iter()
                            .all(|k| self.attrs.contains_key(*k)))
            })
    }
}
