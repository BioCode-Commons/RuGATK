//! Shared segment argument parsing.
use super::{user, HtsResult};
use std::collections::{BTreeMap, HashSet};

pub(super) fn splitAnnotationArgsIntoMap(values: &[&str]) -> HtsResult<BTreeMap<String, String>> {
    let mut mapping = BTreeMap::new();
    for &item in values {
        let pair = item
            .split_once(':')
            .filter(|(_, v)| !v.contains(':'))
            .ok_or_else(|| {
                user(format!(
                    "Bad input: Argument annotation incorrectly formatted: {item}"
                ))
            })?;
        mapping.insert(pair.0.to_owned(), pair.1.to_owned());
    }
    Ok(mapping)
}
pub(super) fn processTranscriptList(values: &[&str]) -> HashSet<String> {
    let trimmed = |s: &str| s.split('.').next().unwrap_or_default().to_owned();
    if let &[path] = values {
        if let Ok(text) = std::fs::read_to_string(path) {
            return text.lines().map(trimmed).collect();
        }
    }
    values.iter().map(|v| trimmed(v)).collect()
}

pub(super) const GENCODE_FIELDS: &[&str] = &[
    "hugoSymbol",
    "ncbiBuild",
    "chromosome",
    "start",
    "end",
    "variantClassification",
    "secondaryVariantClassification",
    "variantType",
    "refAllele",
    "tumorSeqAllele1",
    "tumorSeqAllele2",
    "genomeChange",
    "annotationTranscript",
    "transcriptStrand",
    "transcriptExon",
    "transcriptPos",
    "cDnaChange",
    "codonChange",
    "proteinChange",
    "gcContent",
    "referenceContext",
    "otherTranscripts",
];
pub(super) fn getUnaccountedForAnnotations(map: &mut BTreeMap<String, String>, prefix: &str) {
    map.retain(|key, _| {
        !key.strip_prefix(prefix)
            .is_some_and(|key| GENCODE_FIELDS.contains(&key))
    });
}
