/// Nuclear genetic code, indexed by the first, second and third coding bases.
pub(super) fn getEukaryoticAminoAcidByCodon(triplet: &[u8]) -> Option<char> {
    const RESIDUES: &[u8; 64] = b"FFLLSSSSYY**CC*WLLLLPPPPHHQQRRRRIIIMTTTTNNKKSSRRVVVVAAAADDEEGGGG";
    if triplet.len() != 3 {
        return None;
    }
    let mut key = 0usize;
    for base in triplet {
        key = key * 4
            + match base.to_ascii_uppercase() {
                b'T' => 0,
                b'C' => 1,
                b'A' => 2,
                b'G' => 3,
                _ => return None,
            };
    }
    Some(char::from(RESIDUES[key]))
}
