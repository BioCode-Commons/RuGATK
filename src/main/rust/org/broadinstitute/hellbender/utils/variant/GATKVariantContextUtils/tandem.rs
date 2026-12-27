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
