//! Sample ordering and realignment updates for assembly reads.
use super::{identify, SampleEvidenceLikelihoods};
use crate::{failure::HtsResult, queryname_sam::exception, variant_walker_base_native::internal};
use ruhtsjdk::htsjdk::samtools::SAMRecord;

pub fn switchToNaturalLog(
    samples: &mut [SampleEvidenceLikelihoods],
    isNaturalLog: &mut bool,
) -> HtsResult<()> {
    if *isNaturalLog {
        return Err(exception(
            "java.lang.IllegalStateException",
            "Likelihoods have already been switched to natural log",
        ));
    }
    // MathUtils.log10ToLog multiplies by the binary64 value of Math.log(10).
    for sample in samples {
        for row in &mut sample.values {
            for value in row {
                *value *= std::f64::consts::LN_10;
            }
        }
    }
    *isNaturalLog = true;
    Ok(())
}

/// Realignment pairs use the original sample's read indices, as in
/// AssemblyBasedCallerUtils.realignReadsToTheirBestHaplotype. A read may
/// occur more than once in the evidence. Preserve Java map replacement
/// by equality, even across samples, and do not touch filtered reads.
pub fn changeEvidence(
    samples: &[SampleEvidenceLikelihoods],
    reads: &mut [&mut [SAMRecord]],
    evidenceReplacements: Vec<Vec<(usize, SAMRecord)>>,
) -> HtsResult<()> {
    changeEvidenceRecords(samples, reads, evidenceReplacements, std::convert::identity)
}

pub(crate) fn changeEvidenceRecords<R: std::borrow::Borrow<SAMRecord>>(
    samples: &[SampleEvidenceLikelihoods],
    reads: &mut [&mut [R]],
    evidenceReplacements: Vec<Vec<(usize, SAMRecord)>>,
    own: impl Fn(SAMRecord) -> R,
) -> HtsResult<()> {
    changeEvidenceRecordsWithAliases(samples, reads, evidenceReplacements, own, None)
}

type ReadPosition = (usize, usize);

/// Java installs the same replacement object for equal keys. Retain the
/// last active column as the owner, so its last AR assignment wins. Only
/// extra copies need an entry, and only BAM-out observes their tag writes.
#[derive(Default)]
pub(crate) struct EvidenceAliases {
    copies: Vec<(ReadPosition, ReadPosition)>,
}

impl EvidenceAliases {
    pub(crate) fn is_empty(&self) -> bool {
        self.copies.is_empty()
    }

    pub(crate) fn iter(&self) -> impl Iterator<Item = (ReadPosition, ReadPosition)> + '_ {
        self.copies.iter().copied()
    }

    pub(crate) fn owner(&self, position: ReadPosition) -> ReadPosition {
        self.copies.binary_search_by_key(&position, |&(key, _)| key)
            .map_or(position, |index| self.copies[index].1)
    }

    fn record(
        &mut self,
        samples: &[SampleEvidenceLikelihoods],
        position: ReadPosition,
        mut last: usize,
    ) {
        // last is relative to the start of this sample. A key may span
        // sample boundaries, including empty intervening groups.
        for (s, sample) in samples.iter().enumerate().skip(position.0) {
            let ids = sample.evidence();
            if let Some(&id) = ids.get(last) {
                if position != (s, id) {
                    self.copies.push((position, (s, id)));
                }
                return;
            }
            last -= ids.len();
        }
        unreachable!("last column comes from the same evidence list")
    }
}

pub(crate) fn changeEvidenceRecordsWithAliases<R: std::borrow::Borrow<SAMRecord>>(
    samples: &[SampleEvidenceLikelihoods],
    reads: &mut [&mut [R]],
    evidenceReplacements: Vec<Vec<(usize, SAMRecord)>>,
    own: impl Fn(SAMRecord) -> R,
    mut aliases: Option<&mut EvidenceAliases>,
) -> HtsResult<()> {
    if samples.len() != reads.len() || samples.len() != evidenceReplacements.len() {
        return Err(internal("Read and likelihood sample counts differ"));
    }
    let count = samples.iter().map(|s| s.evidence().len()).sum();
    let mut evidence = Vec::with_capacity(count);
    let mut slots = Vec::with_capacity(count);
    for ((sample, group), updates) in samples.iter().zip(reads.iter()).zip(evidenceReplacements) {
        let base = evidence.len();
        let ids = sample.evidence();
        for &id in ids {
            evidence.push(
                group
                    .get(id)
                    .ok_or_else(|| internal("Missing read for sample likelihood"))?
                    .borrow(),
            );
            slots.push(None);
        }
        for (i, (id, read)) in updates.into_iter().enumerate() {
            let index = if ids.get(i) == Some(&id) {
                i
            } else {
                ids.binary_search(&id)
                    .map_err(|_| internal("Missing replacement evidence"))?
            };
            slots[base + index] = Some(read);
        }
    }
    // Resolve comparisons before changing any SAMRecord. Later evidence
    // columns with the same SAMRecord key override earlier replacements.
    let (keys, latest) = identify(&evidence)?;
    drop(evidence);
    for (i, key) in keys.iter().enumerate() {
        if i != key.first && slots[i].is_some() {
            slots[key.first] = slots[i].take();
        }
    }
    if let Some(out) = aliases.as_deref_mut() {
        out.copies.clear();
    }
    let mut i = 0;
    for (s, (sample, group)) in samples.iter().zip(reads.iter_mut()).enumerate() {
        let start = i;
        for &id in sample.evidence() {
            let first = keys[i].first;
            let replacement = if latest[first] == i {
                slots[first].take()
            } else {
                if let Some(out) = aliases.as_deref_mut() {
                    if slots[first].is_some() {
                        out.record(samples, (s, id), latest[first] - start);
                    }
                }
                slots[first].clone()
            };
            if let Some(read) = replacement {
                group[id] = own(read)
            }
            i += 1;
        }
    }
    if let Some(out) = aliases {
        // HC columns already follow read order. Also accept explicit
        // evidence lists with repeated or reordered read IDs.
        out.copies.sort_unstable_by_key(|&(key, _)| key);
        out.copies.dedup();
    }
    Ok(())
}
