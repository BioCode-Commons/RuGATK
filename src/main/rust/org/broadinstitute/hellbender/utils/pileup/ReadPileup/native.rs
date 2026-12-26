//! ReadPileup.fixOverlaps() for a single locus. A non-deletion read offset
//! is visited just once, so keep the adjusted qualities only for this locus.
#![allow(non_snake_case)]
use crate::{
    failure::HtsResult, fragment_collection_native,
    locus_walker_context::PileupElement,
};
use ruhtsjdk::htsjdk::samtools::SAMUtils;

const SAMTOOLS_OVERLAP_LOW_CONFIDENCE: f64 = 0.8;

fn fixPairOverlappingQualities(rows: &[PileupElement], quals: &mut [u8], i: usize, j: usize) {
    if rows[i].deletion || rows[j].deletion {
        return;
    }
    if rows[i].base == rows[j].base {
        let q = quals[i].wrapping_add(quals[j]) as i8;
        quals[i] = if q < 0 || i32::from(q) > SAMUtils::MAX_PHRED_SCORE {
            SAMUtils::MAX_PHRED_SCORE as u8
        } else {
            q as u8
        };
        quals[j] = 0;
    } else {
        let (high, low) = if (quals[i] as i8) >= (quals[j] as i8) { (i,j) } else { (j,i) };
        quals[high] = (SAMTOOLS_OVERLAP_LOW_CONFIDENCE * f64::from(quals[high] as i8)) as i8 as u8;
        quals[low] = 0;
    }
}

pub(crate) fn fixOverlaps(rows: &[PileupElement], qualities: &mut [u8]) -> HtsResult<()> {
    fragment_collection_native::create(rows, |i, j| {
        fixPairOverlappingQualities(rows, qualities, i, j)
    })
}

pub(crate) fn getPileupString(
    contig: &str, pos: i32, reference: u8, bases: &[u8], qualities: &[u8]
) -> String {
    let quals = qualities.iter().map(|q| q.wrapping_add(33)).collect::<Vec<_>>();
    format!("{contig} {pos} {} {} {}", char::from(reference),
        String::from_utf8_lossy(bases), String::from_utf8_lossy(&quals))
}

/// ReadPileup.getOverlappingFragmentFilteredPileup with baseQualTieBreaker.
/// Sample and read name together implement splitBySample followed by
/// filterSingleSampleForOverlaps. The caller reduces the selected elements
/// to counts, so map iteration order is not observable.
pub(crate) fn getOverlappingFragmentFilteredPileup(
    pileup: &[PileupElement], discardDiscordant: bool,
) -> HtsResult<impl Iterator<Item = &PileupElement>> {
    use std::collections::HashMap;
    let mut retained = HashMap::with_capacity(pileup.len());
    for p in pileup {
        let read = p.read.as_ref().ok_or("Missing pileup read")?;
        retained.entry((p.sample, read.name.as_str()))
            .and_modify(|item: &mut Option<&PileupElement>| {
                if let Some(previous) = *item {
                    if discardDiscordant && previous.base != p.base {
                        // An entry with no element keeps this name in readNamesDeleted.
                        *item = None;
                    } else if (previous.quality as i8) < (p.quality as i8) {
                        *item = Some(p);
                    }
                }
            })
            .or_insert(Some(p));
    }
    Ok(retained.into_values().flatten())
}
