//! GencodeGtfFeature.create(String[], String) and the fields read during
//! gene validation and exon/transcript aggregation.
use crate::{
    reference_types::{Failure, HtsResult},
    simple_interval::SimpleInterval,
};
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
pub(super) struct GencodeGtfFeature {
    pub pos: SimpleInterval,
    pub kind: String,
    pub source: String,
    pub attrs: BTreeMap<String, String>,
    pub line: String,
    pub order: usize,
}
impl GencodeGtfFeature {
    pub fn create(env: &mut jni::JNIEnv, line: &str, line_number: usize) -> HtsResult<Self> {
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
        let mut integer = |s: &str| {
            crate::feature_codec::parseInt(env, s)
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
            let mut value = value.trim_matches(|c: char| c <= ' ').replace('"', "");
            if value.contains(' ') {
                return Err(Failure(
                    2,
                    format!("Expected a key/value pair but found several values {key}/{value}"),
                ));
            }
            if key == "exon_number" {
                value = crate::feature_codec::parseInt(env, &value)
                    .map_err(|_| {
                        malformed(format!(
                            "Could not convert field value into integer: {value}"
                        ))
                    })?
                    .to_string();
            }
            let key = match key {
                "gene_biotype" => "gene_type",
                "transcript_biotype" => "transcript_type",
                v => v,
            };
            attrs.insert(key.to_owned(), value);
        }
        Ok(Self {
            order: line_number,
            pos,
            kind,
            source: fields[1].to_owned(),
            attrs,
            line: line.to_owned(),
        })
    }
    fn key(name: &str) -> &str {
        match name {
            "gene_biotype" => "gene_type",
            "transcript_biotype" => "transcript_type",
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
            "gene_id",
            "transcript_id",
            "gene_type",
            "gene_status",
            "gene_name",
            "transcript_type",
            "transcript_status",
            "transcript_name",
            "exon_number",
            "exon_id",
            "level",
        ];
        let mut values = Vec::new();
        for key in keys {
            if let Some(value) = self.attrs.get(key) {
                match key {
                    "exon_number" => {
                        let n = value.parse::<i32>().expect("validated exon number");
                        if n != -1 {
                            values.push(format!("{key} {n};"))
                        }
                    }
                    "level" => values.push(format!("{key} {value};")),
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
        ["gene_id", "gene_type", "gene_name"]
            .iter()
            .all(|k| self.attrs.contains_key(*k))
            && version.is_none_or(|v| {
                matches!(self.source.as_str(), "ENSEMBL" | "HAVANA")
                    && (v >= 26
                        || ["gene_status", "transcript_status"]
                            .iter()
                            .all(|k| self.attrs.contains_key(*k)))
                    && (v >= 21
                        || ["transcript_id", "transcript_type", "transcript_name"]
                            .iter()
                            .all(|k| self.attrs.contains_key(*k)))
            })
    }
}
