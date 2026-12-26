use super::VC;
use crate::simple_interval::SimpleInterval;

// The caller passes dictionary-wide intervals for an unrestricted traversal.
// Java's TreeSet compares UTF-16 code units.
fn getContigNames(ranges: &[SimpleInterval]) -> Vec<&str> {
    let mut contigs: Vec<_> = ranges.iter().map(SimpleInterval::getContig).collect();
    contigs.sort_unstable_by(|a, b| a.encode_utf16().cmp(b.encode_utf16()));
    contigs.dedup();
    contigs
}
pub(super) fn states(ranges: &[SimpleInterval]) -> Vec<String> {
    getContigNames(ranges)
        .into_iter()
        .chain(std::iter::once("all"))
        .map(str::to_owned)
        .collect()
}
pub(super) fn getRelevantStates(eval: Option<&VC>) -> [Option<&str>; 2] {
    match eval {
        Some(vc) => [Some("all"), Some(vc.getContig())],
        None => [None, None],
    }
}
