//! K-mer support used by ordinary pileup haplotype injection.
use crate::{
    failure::{Failure, HtsResult},
    haplotype_event_native::argument,
    haplotype_native::Haplotype,
};
use ruhtsjdk::htsjdk::samtools::SAMRecord;
use std::collections::{HashMap, HashSet};

/// Kmer keys in this calculation compare only their window bytes. Borrow
/// those windows from the original hard-clipped reads, including overlaps.
pub fn getKmerReadCounts(
    hardClippedPileupReads: &[SAMRecord],
    kmerSize: i32,
) -> HtsResult<HashMap<&[u8], i32>> {
    let mut counts = HashMap::<&[u8], i32>::new();
    for read in hardClippedPileupReads {
        let bases = read.getReadBases().unwrap_or_default();
        if kmerSize == 0 {
            // Java Kmer accepts an empty slice at every boundary.
            let count = counts.entry(&[]).or_default();
            *count = count.wrapping_add((bases.len() as i32).wrapping_add(1));
            continue;
        }
        if kmerSize < 0 {
            return Err(argument(&format!("length must be >= 0 but got {kmerSize}")));
        }
        for key in bases.windows(kmerSize as usize) {
            let count = counts.entry(key).or_default();
            *count = count.wrapping_add(1);
        }
    }
    Ok(counts)
}

/// As in kmerizeSequence, repeated copies of a k-mer within a haplotype
/// contribute at most one point, regardless of their depth in the reads.
fn countSupportedKmers(
    bases: &[u8],
    counts: &HashMap<&[u8], i32>,
    kmerSize: i32,
) -> HtsResult<usize> {
    if kmerSize == 0 {
        return Ok(usize::from(counts.get(&[][..]).is_some_and(|n| *n > 0)));
    }
    if kmerSize < 0 {
        return Err(argument(&format!("length must be >= 0 but got {kmerSize}")));
    }
    let keys = bases.windows(kmerSize as usize);
    let mut seen = HashSet::with_capacity(keys.len());
    Ok(keys
        .filter(|&key| seen.insert(key) && counts.get(key).is_some_and(|n| *n > 0))
        .count())
}

/// Input and output have LinkedHashSet insertion order. A score tie at the
/// cutoff is decided by the base string after ranking, as in GATK.
pub fn filterPileupHaplotypes(
    onlyNewHaplotypes: Vec<Haplotype>,
    kmerReadCounts: &HashMap<&[u8], i32>,
    numPileupHaplotypes: i32,
    kmerSize: i32,
) -> HtsResult<Vec<Haplotype>> {
    if onlyNewHaplotypes.len() as i32 <= numPileupHaplotypes {
        return Ok(onlyNewHaplotypes);
    }
    let mut scored = onlyNewHaplotypes
        .into_iter()
        .map(|h| countSupportedKmers(h.getBases(), kmerReadCounts, kmerSize).map(|s| (s, h)))
        .collect::<HtsResult<Vec<_>>>()?;
    // Stream.skip(numPileupHaplotypes-1) rejects negative values before
    // either the minimum score or the stream limit is evaluated.
    let skip = numPileupHaplotypes.wrapping_sub(1);
    if skip < 0 {
        return Err(argument(&skip.to_string()));
    }
    if skip as usize >= scored.len() {
        return Err(Failure(
            3,
            "java.util.NoSuchElementException: No value present".into(),
        ));
    }
    scored.sort_by(|(a, x), (b, y)| b.cmp(a).then_with(|| x.getBases().cmp(y.getBases())));
    Ok(scored
        .into_iter()
        .take(numPileupHaplotypes as usize)
        .map(|(_, h)| h)
        .collect())
}
