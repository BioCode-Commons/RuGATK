//! SequenceDictionaryUtils.validateDictionaries with default contig ordering checks disabled.
#![allow(non_snake_case)]
use crate::reference_types::{Failure, HtsResult};
use std::collections::HashMap;

pub(crate) fn validateDictionaries(
    name1: &str,
    dict1: &[(String, i32)],
    name2: &str,
    dict2: &[(String, i32)],
    requireSuperset: bool,
) -> HtsResult<()> {
    let first: HashMap<_, _> = dict1.iter().map(|(k, v)| (k, *v)).collect();
    let second: HashMap<_, _> = dict2.iter().map(|(k, v)| (k, *v)).collect();
    // getCommonContigsByName retains the insertion order of the first dictionary.
    let mut common = dict1
        .iter()
        .filter_map(|(k, v)| second.get(k).map(|n| (k, *v, *n)))
        .peekable();
    let reason = if common.peek().is_none() {
        "No overlapping contigs found".to_string()
    } else if let Some((k, a, b)) = common.find(|(_, a, b)| *a != 0 && *b != 0 && a != b) {
        format!("Found contigs with the same name but different lengths:\n  contig {name1} = {k} / {a}\n  contig {name2} = {k} / {b}")
    } else if requireSuperset {
        let missing: Vec<_> = dict2
            .iter()
            .filter(|(k, _)| !first.contains_key(k))
            .map(|(k, _)| k.as_str())
            .collect();
        if missing.is_empty() {
            return Ok(());
        }
        format!("Dictionary {name1} is missing contigs found in dictionary {name2}.  Missing contigs: \n {} \n", missing.join(", "))
    } else {
        return Ok(());
    };
    let names = |dict: &[(String, i32)]| {
        dict.iter()
            .map(|(name, _)| name.as_str())
            .collect::<Vec<_>>()
            .join(", ")
    };
    Err(Failure(2, format!("Input files {name1} and {name2} have incompatible contigs: {reason}.\n  {name1} contigs = [{}]\n  {name2} contigs = [{}]", names(dict1), names(dict2))))
}
