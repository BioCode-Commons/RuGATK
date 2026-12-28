//! Structural variant interval, record and hash utilities.
#![allow(non_snake_case)]
use crate::failure::HtsResult;
#[cfg(feature = "gkl-bgzf")]
use crate::{simple_interval::SimpleInterval, sv_call_record_utils::argument, sv_interval::SVInterval};
use ruhtsjdk::htsjdk::samtools::SAMSequenceDictionary;

/// Preserve dictionary encounter order and the exact, untrimmed exclusion
/// names read by Files.lines. A file name extension does not select a codec.
pub fn getCanonicalChromosomes<'d>(
    nonCanonicalContigNamesFile: Option<&str>,
    dictionary: &'d SAMSequenceDictionary,
) -> HtsResult<rupicard_jdk::java::util::linked_hash_set::LinkedHashSet<&'d str>> {
    use crate::failure::{DetailedFailure, Failure};
    use ruhtsjdk::htsjdk::io::{HtsPath, IOPath};
    use rupicard_jdk::java::util::linked_hash_set::LinkedHashSet;
    use std::io::{BufRead, BufReader, ErrorKind};

    fn unchecked(cause: String) -> Failure {
        DetailedFailure(3, format!("java.io.UncheckedIOException: {cause}"), Some(cause))
    }
    let mut excluded = LinkedHashSet::withCapacity(16).expect("valid capacity");
    if let Some(file) = nonCanonicalContigNamesFile {
        let source = HtsPath::new(file).map_err(|e| Failure(3, e.to_string()))?;
        let path = source.toPath().map_err(|e| Failure(3, e.to_string()))?;
        let input = std::fs::File::open(path).map_err(|error| {
            let class = match error.kind() {
                ErrorKind::NotFound => "NoSuchFileException",
                ErrorKind::PermissionDenied => "AccessDeniedException",
                _ => "FileSystemException",
            };
            DetailedFailure(2,
                format!("org.broadinstitute.hellbender.exceptions.UserException: Can't read nonCanonicalContigNamesFile file {file}"),
                Some(format!("java.nio.file.{class}: {}", path.display())))
        })?;
        let mut input = BufReader::new(input);
        let mut raw = Vec::new();
        loop {
            raw.clear();
            let length = input.read_until(b'\n', &mut raw).map_err(|error| {
                let message = error.to_string();
                let reason = message.split(" (os error ").next().unwrap_or(&message);
                unchecked(format!("java.io.IOException: {reason}"))
            })?;
            if length == 0 {
                break;
            }
            let line = std::str::from_utf8(&raw).map_err(|error| {
                let count = error.error_len().unwrap_or(length - error.valid_up_to());
                unchecked(format!("java.nio.charset.MalformedInputException: Input length = {count}"))
            })?;
            for name in line.strip_suffix('\n').unwrap_or(line).split('\r') {
                if !name.is_empty() {
                    excluded.add(name.to_owned());
                }
            }
        }
    }
    let mut allContigs = LinkedHashSet::withCapacity(16).expect("valid capacity");
    for seq in dictionary.getSequences() {
        let name = seq.getSequenceName()
            .ok_or_else(|| Failure(3, "Sequence dictionary entry has no name".into()))?;
        if !excluded.contains(name) {
            allContigs.add(name);
        }
    }
    Ok(allContigs)
}

pub(crate) fn getAttributeAsStringList(
    vc: &ruhtsjdk::htsjdk::variant::variantcontext::VariantContext,
    attributeKey: &str,
) -> Vec<String> {
    getAttributeAsStringStream(vc, attributeKey).collect()
}

fn getAttributeAsStringStream(
    vc: &ruhtsjdk::htsjdk::variant::variantcontext::VariantContext,
    attributeKey: &str,
) -> impl Iterator<Item = String> {
    // HTSJDK supplies either a list or comma-separated strings. Like Java
    // String.split(",", 0), discard trailing empty fields only if split.
    vc.getAttributeAsStringList(attributeKey, "").into_iter().flat_map(|value| {
        let value = value.unwrap_or_default();
        if !value.contains(',') {
            return vec![value];
        }
        let mut parts = value.split(',').map(str::to_owned).collect::<Vec<_>>();
        while parts.last().is_some_and(String::is_empty) {
            parts.pop();
        }
        parts
    })
}

pub const GATKSV_CONTIG_ALIGNMENTS_READ_GROUP_ID: &str = "GATKSVContigAlignments";

pub fn getSamRecordComparator(
    sortOrder: ruhtsjdk::htsjdk::samtools::SortOrder,
) -> HtsResult<Box<dyn ruhtsjdk::htsjdk::samtools::SAMRecordComparator + Send + Sync>> {
    use ruhtsjdk::htsjdk::samtools::SortOrder;
    match sortOrder {
        SortOrder::queryname | SortOrder::coordinate => {
            Ok(sortOrder.getComparatorInstance().expect("SAM record order"))
        }
        _ => Err(crate::variant_walker::native::user(
            "Unsupported assembly alignment sort order specified",
        )),
    }
}

pub(crate) fn getSampleId(
    header: &ruhtsjdk::htsjdk::samtools::SAMFileHeader,
) -> HtsResult<Option<&str>> {
    use crate::failure::Failure;
    use rupicard_jdk::java::{lang::j_str::JStr,util::hash_set::HashSet};
    let groups = header.getReadGroups();
    if let Some(first) = groups.first() {
        let sample = first.getSample();
        if groups.iter().skip(1).all(|g| g.getSample() == sample) {
            return Ok(sample);
        }
    }
    // Collectors.toSet() prints the JDK bucket traversal in its diagnostic.
    let mut sampleSet = HashSet::new();
    let unsupported = |e| Failure(69,format!("Unsupported sample name set: {e:?}"));
    for group in groups {
        sampleSet.add(group.getSample().map(JStr::from)).map_err(unsupported)?;
    }
    let mut names = Vec::new();
    for sample in sampleSet.iter().map_err(unsupported)? {
        names.push(match sample {
            Some(value) => value.to_rust_string().map_err(|e| Failure(69,e.to_string()))?,
            None => "null".to_owned(),
        });
    }
    Err(Failure(3,format!(
        "java.lang.IllegalStateException: Read groups must contain reads from one and only one sample, but we are finding the following ones in the given header: \t[{}]",
        names.join(", ")
    )))
}

#[cfg(feature = "gkl-bgzf")]
pub(crate) fn getContigIDFromName(
    name: &str,
    dictionary: &SAMSequenceDictionary,
) -> HtsResult<i32> {
    let id = dictionary.getSequenceIndex(name);
    if id < 0 {
        return Err(argument(format!(
            "Contig {name} not in provided contig ID to name map"
        )));
    }
    Ok(id)
}
#[cfg(feature = "gkl-bgzf")]
pub(crate) fn locatableToSVInterval(
    interval: &SimpleInterval,
    dictionary: &SAMSequenceDictionary,
) -> HtsResult<SVInterval> {
    SVInterval::new(
        getContigIDFromName(interval.getContig(), dictionary)?,
        interval.getStart(),
        interval.getEnd().wrapping_add(1),
    )
}

pub(crate) const FNV64_DEFAULT_SEED: i64 = 14_695_981_039_346_656_037_u64 as i64;

/// SVUtils.fnvLong64 visits the most significant byte first.
#[inline]
pub(crate) fn fnvLong64(start: i64, toHash: i64) -> i64 {
    toHash.to_be_bytes().into_iter().fold(start, |hash, byte| {
        (hash ^ i64::from(byte)).wrapping_mul(1_099_511_628_211)
    })
}

pub(crate) fn uniquify(
    coll1: Option<&[crate::sv_kmer_long::SVKmerLong]>,
    coll2: Option<&[crate::sv_kmer_long::SVKmerLong]>,
) -> HtsResult<crate::hopscotch_set_spark::HopscotchSetSpark<crate::sv_kmer_long::SVKmerLong>> {
    let null = |which: &str| crate::failure::Failure(3,
        format!("java.lang.IllegalArgumentException: {which} collection of kmers is null")
    );
    let first = coll1.ok_or_else(|| null("first"))?;
    let second = coll2.ok_or_else(|| null("second"))?;
    let mut kmers = crate::hopscotch_set_spark::HopscotchSetSpark::new(
        (first.len() as i32).wrapping_add(second.len() as i32)
    );
    for &kmer in first.iter().chain(second) {
        kmers.add(kmer)?;
    }
    Ok(kmers)
}
