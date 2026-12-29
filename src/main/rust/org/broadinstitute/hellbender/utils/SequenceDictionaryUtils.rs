//! SequenceDictionaryUtils on header records in their original dictionary order.
//! A SAMSequenceDictionary has unique primary names. Aliases do not add names
//! to the intersection, and a zero (unknown) length matches any length.
#![allow(non_snake_case)]
use crate::failure::{Failure, HtsResult};
use std::collections::{HashMap, HashSet};
use std::fmt::Write;

type Record = (String, i32);

#[allow(non_camel_case_types, clippy::upper_case_acronyms)]
#[derive(Debug, Copy, Clone, Eq, PartialEq)]
pub enum SequenceDictionaryCompatibility {
    IDENTICAL,
    COMMON_SUBSET,
    SUPERSET,
    NO_COMMON_CONTIGS,
    UNEQUAL_COMMON_CONTIGS,
    NON_CANONICAL_HUMAN_ORDER,
    OUT_OF_ORDER,
    DIFFERENT_INDICES,
}

/// Existing callers pass requireSuperset explicitly and leave ordering disabled.
pub fn validateDictionaries(
    name1: &str,
    dict1: &[Record],
    name2: &str,
    dict2: &[Record],
    requireSuperset: bool,
) -> HtsResult<()> {
    validateDictionariesWithOptions(name1, dict1, name2, dict2, requireSuperset, false)
}

pub fn validateCRAMDictionaryAgainstReference(
    referenceDictionary: &[Record],
    cramDictionary: &[Record],
) -> HtsResult<()> {
    validateDictionaries(
        "reference",
        referenceDictionary,
        "reads",
        cramDictionary,
        true,
    )
}

pub fn validateDictionariesWithOptions(
    name1: &str,
    dict1: &[Record],
    name2: &str,
    dict2: &[Record],
    requireSuperset: bool,
    checkContigOrdering: bool,
) -> HtsResult<()> {
    validateAndClassifyDictionaries(
        name1, dict1, name2, dict2, requireSuperset, checkContigOrdering,
    )
    .map(|_| ())
}

/// Reuse the comparison made during validation when selecting the dictionary
/// whose sequence indices can be sent directly to a reader.
pub(crate) fn validateAndClassifyDictionaries(
    name1: &str,
    dict1: &[Record],
    name2: &str,
    dict2: &[Record],
    requireSuperset: bool,
    checkContigOrdering: bool,
) -> HtsResult<SequenceDictionaryCompatibility> {
    use SequenceDictionaryCompatibility::*;
    let names = |dict: &[Record]| getContigNamesList(dict).join(", ");
    let comparison = compare(dict1, dict2, checkContigOrdering);
    let reason = match comparison {
        Comparison::Unequal((k, a), (other, b)) => format!(
            "Found contigs with the same name but different lengths:\n  contig {name1} = {k} / {a}\n  contig {name2} = {other} / {b}"
        ),
        Comparison::Lexicographic(first) => {
            let (name, dict) = if first { (name1, dict1) } else { (name2, dict2) };
            return Err(Failure(2, format!(
                "Lexicographically sorted human genome sequence detected in {name}.\
                 \nFor safety's sake the GATK requires human contigs in karyotypic order: 1, 2, ..., 10, 11, ..., 20, 21, 22, X, Y with M either leading or trailing these contigs.\
                 \nThis is because all distributed GATK resources are sorted in karyotypic order, and your processing will fail when you need to use these files.\
                 \nYou can use the ReorderSam utility to fix this problem: http://gatkforums.broadinstitute.org/discussion/58/companion-utilities-reordersam\
                 \n  {name} contigs = [{}]", names(dict)
            )));
        }
        Comparison::Status(status @ (IDENTICAL | SUPERSET)) => return Ok(status),
        Comparison::Status(COMMON_SUBSET) if !requireSuperset => return Ok(COMMON_SUBSET),
        Comparison::Status(COMMON_SUBSET) => {
            // Only the error path needs a reverse lookup for the missing names.
            let present: HashSet<_> = dict1.iter().map(|(k, _)| k.as_str()).collect();
            let missing: Vec<_> = dict2
                .iter()
                .filter_map(|(k, _)| (!present.contains(k.as_str())).then_some(k.as_str()))
                .collect();
            format!("Dictionary {name1} is missing contigs found in dictionary {name2}.  Missing contigs: \n {} \n", missing.join(", "))
        }
        Comparison::Status(NO_COMMON_CONTIGS) => "No overlapping contigs found".to_owned(),
        Comparison::Status(OUT_OF_ORDER) => format!(
            "The relative ordering of the common contigs in {name1} and {name2} is not the same; to fix this please see: \
             (https://www.broadinstitute.org/gatk/guide/article?id=1328),  which describes reordering contigs in BAM and VCF files."
        ),
        Comparison::Status(DIFFERENT_INDICES) => "One or more contigs common to both dictionaries have \
            different indices (ie., absolute positions) in each dictionary. Code \
            that is sensitive to contig ordering can fail when this is the case. \
            You should fix the sequence dictionaries so that all shared contigs \
            occur at the same absolute positions in both dictionaries.".to_owned(),
        Comparison::Status(other) => {
            return Err(Failure(3, format!(
                "org.broadinstitute.hellbender.exceptions.GATKException: Unexpected SequenceDictionaryComparison type: {other:?}"
            )));
        }
    };
    Err(Failure(2, format!("Input files {name1} and {name2} have incompatible contigs: {reason}.\n  {name1} contigs = [{}]\n  {name2} contigs = [{}]", names(dict1), names(dict2))))
}

// Keep the first mismatch for validateDictionaries. Java rescans the
// dictionaries to recover this information after classifying a failure.
enum Comparison<'a> {
    Status(SequenceDictionaryCompatibility),
    Unequal(&'a Record, &'a Record),
    Lexicographic(bool),
}

pub fn compareDictionaries(
    first: &[Record],
    second: &[Record],
    checkContigOrdering: bool,
) -> SequenceDictionaryCompatibility {
    use SequenceDictionaryCompatibility::*;
    match compare(first, second, checkContigOrdering) {
        Comparison::Status(status) => status,
        Comparison::Unequal(..) => UNEQUAL_COMMON_CONTIGS,
        Comparison::Lexicographic(_) => NON_CANONICAL_HUMAN_ORDER,
    }
}

fn compare<'a>(
    first: &'a [Record],
    second: &'a [Record],
    checkContigOrdering: bool,
) -> Comparison<'a> {
    use SequenceDictionaryCompatibility::*;
    if checkContigOrdering {
        if nonCanonicalHumanContigOrder(first) {
            return Comparison::Lexicographic(true);
        }
        if nonCanonicalHumanContigOrder(second) {
            return Comparison::Lexicographic(false);
        }
    }
    if first.is_empty() || second.is_empty() {
        return Comparison::Status(NO_COMMON_CONTIGS);
    }
    // Equal names in equal order are common on repeated input headers.
    // No index or temporary sequence list is needed in this case.
    if first.len() == second.len()
        && first
            .iter()
            .zip(second)
            .all(|(a, b)| sequenceRecordsAreEquivalent(Some(a), Some(b)))
    {
        return Comparison::Status(IDENTICAL);
    }
    let mut order = CommonOrder::default();
    let pairs = getSequencesOfName(first, second).inspect(|&(i, j)| {
        order.count += 1;
        if checkContigOrdering {
            order.observe(i, j);
        }
    });
    if let Err((a, b)) = commonContigsHaveSameLengths(first, second, pairs) {
        return Comparison::Unequal(a, b);
    }
    // Ordered equality was handled above. The two ordering checks have
    // different precedence, and are both optional for ordinary read inputs.
    Comparison::Status(if order.count == 0 {
        NO_COMMON_CONTIGS
    } else if checkContigOrdering && !order.commonContigsAreInSameRelativeOrder() {
        OUT_OF_ORDER
    } else if checkContigOrdering && !order.commonContigsAreAtSameIndices() {
        DIFFERENT_INDICES
    } else if supersets(order.count, second) {
        SUPERSET
    } else {
        COMMON_SUBSET
    })
}

// Matching primary names are unique and their lengths have already passed
// sequenceRecordsAreEquivalent. This is equivalent to the second lookup pass.
fn supersets(common: usize, second: &[Record]) -> bool {
    common == second.len()
}

fn commonContigsHaveSameLengths<'a>(
    first: &'a [Record],
    second: &'a [Record],
    pairs: impl Iterator<Item = (usize, usize)>,
) -> Result<(), (&'a Record, &'a Record)> {
    match findDisequalCommonContigs(first, second, pairs) {
        Some(pair) => Err(pair),
        None => Ok(()),
    }
}

fn findDisequalCommonContigs<'a>(
    first: &'a [Record],
    second: &'a [Record],
    pairs: impl Iterator<Item = (usize, usize)>,
) -> Option<(&'a Record, &'a Record)> {
    pairs
        .map(|(i, j)| (&first[i], &second[j]))
        .find(|&(a, b)| !sequenceRecordsAreEquivalent(Some(a), Some(b)))
}

pub fn sequenceRecordsAreEquivalent(first: Option<&Record>, second: Option<&Record>) -> bool {
    match (first, second) {
        (None, None) => true,
        (Some((a, x)), Some((b, y))) => (x == y || *x == 0 || *y == 0) && a == b,
        _ => false,
    }
}

fn nonCanonicalHumanContigOrder(dictionary: &[Record]) -> bool {
    let mut one = None;
    let mut two = None;
    let mut ten = None;
    for (i, record) in dictionary.iter().enumerate() {
        if isHumanSeqRecord(record, ["1", "chr1"], [247249719, 249250621]) {
            one = Some(i);
        } else if isHumanSeqRecord(record, ["2", "chr2"], [242951149, 243199373]) {
            two = Some(i);
        } else if isHumanSeqRecord(record, ["10", "chr10"], [135374737, 135534747]) {
            ten = Some(i);
        }
    }
    matches!((one, two, ten), (Some(a), Some(b), Some(c)) if !(a < b && b < c))
}

fn isHumanSeqRecord(record: &Record, names: [&str; 2], lengths: [i32; 2]) -> bool {
    names.contains(&record.0.as_str()) && lengths.contains(&record.1)
}

#[derive(Default)]
struct CommonOrder {
    count: usize,
    last: Option<usize>,
    disordered: bool,
    shifted: bool,
}

impl CommonOrder {
    fn observe(&mut self, first: usize, second: usize) {
        self.disordered |= self.last.is_some_and(|previous| previous >= second);
        self.shifted |= first != second;
        self.last = Some(second);
    }

    fn commonContigsAreInSameRelativeOrder(&self) -> bool {
        !self.disordered
    }

    fn commonContigsAreAtSameIndices(&self) -> bool {
        !self.shifted
    }
}

// Iterating in first-dictionary order avoids sorting a pair of record lists.
// The second index is the absolute position within the original dictionary.
fn getSequencesOfName<'a>(
    first: &'a [Record],
    second: &'a [Record],
) -> impl Iterator<Item = (usize, usize)> + 'a {
    let index: HashMap<_, _> = second
        .iter()
        .enumerate()
        .map(|(j, (name, _))| (name, j))
        .collect();
    first
        .iter()
        .enumerate()
        .filter_map(move |(i, (name, _))| index.get(name).map(|&j| (i, j)))
}

/// Materialize the ordered intersection only for callers that need its names.
pub fn getCommonContigsByName<'a>(first: &'a [Record], second: &[Record]) -> Vec<&'a str> {
    let mut available: HashSet<_> = second.iter().map(|(name, _)| name.as_str()).collect();
    first
        .iter()
        .filter_map(|(name, _)| available.remove(name.as_str()).then_some(name.as_str()))
        .collect()
}

/// A first-encounter-order view of the original Java LinkedHashSet.
pub fn getContigNames(dict: &[Record]) -> Vec<&str> {
    let mut seen = HashSet::with_capacity(dict.len());
    dict.iter()
        .filter_map(|(name, _)| seen.insert(name.as_str()).then_some(name.as_str()))
        .collect()
}

pub fn getContigNamesList(dict: &[Record]) -> Vec<&str> {
    dict.iter().map(|(name, _)| name.as_str()).collect()
}

pub fn getDictionaryAsString(dict: &[Record]) -> String {
    let mut out = String::from("[ ");
    for (name, length) in dict {
        let _ = write!(out, "{name}(length:{length}) ");
    }
    out.push(']');
    out
}
