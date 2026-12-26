/// Only the forward reference pair starting at this locus is considered.
pub(super) const ALL: [&str; 3] = ["all", "CpG", "non_CpG"];
pub(super) fn getRelevantStates(bases: &[u8]) -> [Option<&'static str>; 2] {
    [
        Some(ALL[0]),
        Some(ALL[if bases.starts_with(b"CG") { 1 } else { 2 }]),
    ]
}
