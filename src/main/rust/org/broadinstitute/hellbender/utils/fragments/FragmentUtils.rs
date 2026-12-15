//! Default overlapping mate SNV adjustment; HC passes empty indel overrides.
#![allow(non_snake_case)]
use crate::{
    locus_iterator_by_state::LocusRead,
    read_utils::{getReadIndexForReferenceCoordinateInCigar, getSoftStart},
    reference_types::{Failure, HtsResult},
};
const HALF_OF_DEFAULT_PCR_SNV_ERROR_QUAL: i8 = 20;
pub(crate) fn adjustQualsOfOverlappingPairedFragments(
    left: &mut LocusRead,
    right: &mut LocusRead,
) -> HtsResult<()> {
    let soft = |r: &LocusRead| getSoftStart(r.start, &r.cigar);
    let (a, b) = if soft(left) < soft(right) {
        (left, right)
    } else {
        (right, left)
    };
    if a.end < b.start || a.contig != b.contig {
        return Ok(());
    }
    let lookup =
        |r: &LocusRead, pos: i32| getReadIndexForReferenceCoordinateInCigar(soft(r), &r.cigar, pos).map(|(i, e)| (i, e.operator));
    let Some((offset, op)) = lookup(a, b.start) else {
        return Ok(());
    };
    if matches!(op, b'H' | b'S') {
        return Ok(());
    }
    let index = |r: &LocusRead, pos: i32| lookup(r, pos).map_or(-1, |p| p.0);
    let second = index(b, b.start);
    let n = (index(a, a.end) - offset).min(index(b, b.end) - second) + 1;
    for i in 0..n {
        let x = (offset + i) as usize;
        let y = (second + i) as usize;
        if x >= a.bases.len() || y >= b.bases.len() {
            return Err(Failure(
                3,
                "java.lang.ArrayIndexOutOfBoundsException".into(),
            ));
        }
        if a.bases[x] == b.bases[y] {
            a.quals[x] = (a.quals[x] as i8).min(HALF_OF_DEFAULT_PCR_SNV_ERROR_QUAL) as u8;
            b.quals[y] = (b.quals[y] as i8).min(HALF_OF_DEFAULT_PCR_SNV_ERROR_QUAL) as u8;
        } else {
            a.quals[x] = 0;
            b.quals[y] = 0;
        }
    }
    Ok(())
}
