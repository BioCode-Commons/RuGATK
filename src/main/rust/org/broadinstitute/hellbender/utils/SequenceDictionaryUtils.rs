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

#[allow(non_camel_case_types, clippy::upper_case_acronyms)]
#[derive(Debug, Copy, Clone, Eq, PartialEq)]
pub(crate) enum SequenceDictionaryCompatibility {
    IDENTICAL,
    COMMON_SUBSET,
    SUPERSET,
    NO_COMMON_CONTIGS,
    UNEQUAL_COMMON_CONTIGS,
    NON_CANONICAL_HUMAN_ORDER,
    OUT_OF_ORDER,
    DIFFERENT_INDICES,
}

fn nonCanonicalHumanContigOrder(dictionary: &[(String, i32)]) -> bool {
    let mut one = None;
    let mut two = None;
    let mut ten = None;
    for (i, (name, length)) in dictionary.iter().enumerate() {
        match (name.as_str(), *length) {
            ("1" | "chr1", 247249719 | 249250621) => one = Some(i),
            ("2" | "chr2", 242951149 | 243199373) => two = Some(i),
            ("10" | "chr10", 135374737 | 135534747) => ten = Some(i),
            _ => (),
        }
    }
    matches!((one,two,ten),(Some(a),Some(b),Some(c)) if !(a<b && b<c))
}

pub(crate) fn compareDictionaries(
    first: &[(String, i32)],
    second: &[(String, i32)],
    checkContigOrdering: bool,
) -> SequenceDictionaryCompatibility {
    use SequenceDictionaryCompatibility::*;
    if checkContigOrdering
        && (nonCanonicalHumanContigOrder(first) || nonCanonicalHumanContigOrder(second))
    {
        return NON_CANONICAL_HUMAN_ORDER;
    }
    let other: HashMap<_, _> = second
        .iter()
        .enumerate()
        .map(|(i, (k, n))| (k, (i, *n)))
        .collect();
    let common: Vec<_> = first
        .iter()
        .enumerate()
        .filter_map(|(i, (k, n))| other.get(k).map(|&(j, m)| (i, j, *n, m)))
        .collect();
    if common.is_empty() {
        return NO_COMMON_CONTIGS;
    }
    if common
        .iter()
        .any(|&(_, _, a, b)| a != b && a != 0 && b != 0)
    {
        return UNEQUAL_COMMON_CONTIGS;
    }
    let ordered = common.windows(2).all(|pair| pair[0].1 < pair[1].1);
    if checkContigOrdering && !ordered {
        OUT_OF_ORDER
    } else if ordered && common.len() == first.len() && common.len() == second.len() {
        IDENTICAL
    } else if checkContigOrdering && common.iter().any(|(i, j, _, _)| i != j) {
        DIFFERENT_INDICES
    } else if common.len() == second.len() {
        SUPERSET
    } else {
        COMMON_SUBSET
    }
}
