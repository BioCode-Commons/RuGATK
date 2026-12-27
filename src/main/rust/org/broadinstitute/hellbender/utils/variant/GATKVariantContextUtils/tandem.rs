#![allow(non_snake_case)]
pub(crate) fn findNumberOfRepetitions(unit: &[u8], bases: &[u8], leading: bool) -> i32 {
    if !leading {
        return bases
            .rchunks_exact(unit.len())
            .take_while(|chunk| *chunk == unit)
            .count() as i32;
    }
    bases
        .chunks_exact(unit.len())
        .take_while(|chunk| *chunk == unit)
        .count() as i32
}

pub fn findRepeatedSubstring(bases: &[u8]) -> usize {
    for length in 1..=bases.len() {
        let prefix = &bases[..length];
        // Arrays.copyOfRange pads a short final piece with zero bytes.
        if bases[length..]
            .chunks(length)
            .all(|piece| prefix.starts_with(piece) && prefix[piece.len()..].iter().all(|&b| b == 0))
        {
            return length;
        }
    }
    bases.len() + 1
}

pub fn getNumTandemRepeatUnitsForBases(
    reference: &[u8],
    alternate: &[u8],
    remaining: &[u8],
) -> ([i32; 2], Vec<u8>) {
    let longer = if alternate.len() > reference.len() {
        alternate
    } else {
        reference
    };
    let size = findRepeatedSubstring(longer);
    let unit = if longer.is_empty() {
        vec![0]
    } else {
        longer[..size].to_vec()
    };
    let existing = findNumberOfRepetitions(&unit, reference, true);
    let counts = [reference, alternate].map(|a| {
        findNumberOfRepetitions(&unit, &[a, remaining].concat(), true).wrapping_sub(existing)
    });
    (counts, unit)
}
