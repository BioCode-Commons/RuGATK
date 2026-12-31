//! GATK 4.7 LongHomopolymerHaplotypeCollapsingEngine, variant-recaller
//! entry point. Each RegionHaplotype shares the same reference interval.
#![allow(non_snake_case)]
use crate::{
    cigar_utils::operation,
    failure::HtsResult,
    haplotype_region_walker::RegionHaplotype,
    queryname_sam::exception,
    smith_waterman::{align, Alignment, Operator, OverhangStrategy, Parameters},
};
use ruhtsjdk::htsjdk::samtools::util::SequenceUtil;

pub(crate) struct LongHomopolymerHaplotypeCollapsingEngine {
    pub hmerSizeThreshold: usize,
    pub partialMode: bool,
    pub alignmentParameters: Parameters,
}

pub(crate) struct Restored {
    pub haplotypes: Vec<RegionHaplotype>,
    pub alignment: Vec<(i32, bool)>,
}

impl LongHomopolymerHaplotypeCollapsingEngine {
    pub fn needsCollapsing(bases: &[u8], threshold: usize) -> bool {
        let mut repeated = 0;
        let mut last = 0;
        for &base in bases {
            if base == last {
                repeated += 1;
                if repeated >= threshold {
                    return true;
                }
            } else {
                last = base;
                repeated = 0;
            }
        }
        false
    }

    fn collapseBases(&self, bases: &mut Vec<u8>) {
        let mut last = 0;
        let mut repeated = 0;
        let mut first = true;
        bases.retain(|&base| {
            if base == last {
                repeated += 1;
                first || repeated < self.hmerSizeThreshold
            } else {
                if last != 0 {
                    first = false
                }
                last = base;
                repeated = 0;
                true
            }
        });
    }

    fn sameBase(refBases: &[u8], offset: isize, base: u8, length: usize) -> bool {
        offset >= 0
            && refBases
                .get(offset as usize..offset as usize + length)
                .is_some_and(|run| run.iter().all(|&x| x == base))
    }
    fn onHomoPolymer(&self, refBases: &[u8], offset: isize, base: u8) -> bool {
        (0..self.hmerSizeThreshold).any(|tick| {
            Self::sameBase(
                refBases,
                offset + tick as isize,
                base,
                self.hmerSizeThreshold,
            )
        })
    }

    fn align(&self, reference: &[u8], bases: &[u8]) -> HtsResult<Alignment> {
        align(
            reference,
            bases,
            self.alignmentParameters,
            OverhangStrategy::Indel,
        )
        .map_err(|err| exception("java.lang.IllegalArgumentException", err))
    }

    fn uncollapseByRef(
        &self,
        bases: &[u8],
        reference: &[u8],
        alignment: &Alignment,
    ) -> (Vec<u8>, bool) {
        let mut b = alignment.alignment_offset as usize;
        let mut r = 0;
        let mut result = Vec::with_capacity(bases.len());
        let mut collapsed = false;
        let t = self.hmerSizeThreshold;
        for e in &alignment.cigar {
            let end = r + e.length;
            if e.operator != Operator::Deletion {
                result.extend_from_slice(&bases[b..b + e.length]);
                b += e.length;
            } else {
                let fwd = &bases[b..(b + t).min(bases.len())];
                let back = &bases[b.saturating_sub(t)..b];
                if Self::needsCollapsing(fwd, t - 1) || Self::needsCollapsing(back, t - 1) {
                    let deleted = &reference[r..end];
                    let left = deleted[0];
                    let right = deleted[e.length - 1];
                    if self.onHomoPolymer(reference, r as isize - t as isize, left) {
                        for &base in deleted {
                            if self.partialMode && base != left {
                                break;
                            }
                            result.push(left);
                        }
                        collapsed = true;
                    } else if self.onHomoPolymer(reference, end as isize, right) {
                        for &base in deleted.iter().rev() {
                            if self.partialMode && base != right {
                                break;
                            }
                            result.push(right);
                        }
                        collapsed = true;
                    }
                }
            }
            if matches!(e.operator, Operator::Match | Operator::Deletion) {
                r = end;
            }
        }
        (result, collapsed)
    }

    fn uncollapseSingleHaplotype(
        &self,
        bases: &[u8],
        reference: &[u8],
        reverseRef: &[u8],
        limitToHmerSizeThreshold: bool,
    ) -> HtsResult<(Vec<u8>, bool, Alignment)> {
        let original = self.align(reference, bases)?;
        let (mut expanded, mut collapsed) = self.uncollapseByRef(bases, reference, &original);
        let mut reverse = bases.to_vec();
        SequenceUtil::reverseComplementInPlace(&mut reverse);
        let alignment = self.align(reverseRef, &reverse)?;
        let (mut other, otherFlag) = self.uncollapseByRef(&reverse, reverseRef, &alignment);
        if other.len() > expanded.len() {
            SequenceUtil::reverseComplementInPlace(&mut other);
            expanded = other;
            collapsed = otherFlag;
        }
        if limitToHmerSizeThreshold {
            self.collapseBases(&mut expanded);
        }
        let realigned = if expanded == bases {
            original
        } else {
            self.align(reference, &expanded)?
        };
        Ok((expanded, collapsed, realigned))
    }

    pub fn uncollapseHmersInHaplotypes(
        &self,
        haplotypes: &[RegionHaplotype],
        reference: &[u8],
    ) -> HtsResult<Option<Restored>> {
        if self.hmerSizeThreshold == 0 || !Self::needsCollapsing(reference, self.hmerSizeThreshold)
        {
            return Ok(None);
        }
        let mut reverse = reference.to_vec();
        SequenceUtil::reverseComplementInPlace(&mut reverse);
        let mut result = Restored {
            haplotypes: Vec::with_capacity(haplotypes.len()),
            alignment: Vec::with_capacity(haplotypes.len()),
        };
        for hap in haplotypes {
            let (bases, collapsed, alignment) =
                self.uncollapseSingleHaplotype(&hap.bases, reference, &reverse, true)?;
            let cigar = Self::restoredCigar(&alignment);
            result.haplotypes.push(RegionHaplotype {
                genomeLocation: hap.genomeLocation.clone(),
                bases,
                cigar,
            });
            result
                .alignment
                .push((alignment.alignment_offset, collapsed));
        }
        Ok(Some(result))
    }
}

// Somatic calling restores sequence after realignment. Unlike the recaller,
// it keeps expanded runs and combines equal sequences before allele filtering.
impl LongHomopolymerHaplotypeCollapsingEngine {
    pub(crate) fn restoreSomatic(
        &self,
        haps: &[crate::haplotype_native::Haplotype],
        full: &[u8],
        padded: &crate::simple_interval::SimpleInterval,
        original: &crate::simple_interval::SimpleInterval,
        samples: &mut [crate::allele_likelihoods_native::SampleEvidenceLikelihoods],
    ) -> HtsResult<Option<Vec<crate::haplotype_native::Haplotype>>> {
        use crate::{
            allele_likelihoods_native::{newToOldAlleleIndexMap, SampleEvidenceLikelihoods},
            haplotype_native::Haplotype,
            variant_walker_base_native::internal,
        };
        let slice = |location: &crate::simple_interval::SimpleInterval| -> HtsResult<&[u8]> {
            if location.getContig() != padded.getContig()
                || location.getStart() < padded.getStart()
                || location.getEnd() > padded.getEnd()
            {
                return Err(internal("Haplotype outside its reference interval"));
            }
            let a = (location.getStart() - padded.getStart()) as usize;
            let b = (location.getEnd() - padded.getStart()) as usize;
            full.get(a..=b)
                .ok_or_else(|| internal("Reference slice out of bounds"))
        };
        if self.hmerSizeThreshold == 0
            || !Self::needsCollapsing(slice(original)?, self.hmerSizeThreshold)
        {
            return Ok(None);
        }
        let reference = haps
            .iter()
            .find(|h| h.isReference())
            .ok_or_else(|| internal("Missing reference haplotype for flow alignment"))?;
        let mut restored = Vec::with_capacity(haps.len());
        for (i, h) in haps.iter().enumerate() {
            let region = h
                .getGenomeLocation()
                .ok_or_else(|| internal("Missing haplotype interval for flow alignment"))?;
            let mut new = if h.isReference() {
                let mut item = Haplotype::new(h.getBases(), true)?;
                item.setCigar(
                    h.getCigar()
                        .ok_or_else(|| internal("Missing reference haplotype CIGAR"))?,
                )?;
                item.setAlignmentStartHapwrtRef(h.getAlignmentStartHapwrtRef());
                item.setKmerSize(h.getKmerSize());
                item.setCollapsed(h.isCollapsed());
                item
            } else {
                let local = slice(region)?;
                let mut reverse = local.to_vec();
                SequenceUtil::reverseComplementInPlace(&mut reverse);
                let (bases, collapsed, alignment) =
                    self.uncollapseSingleHaplotype(h.getBases(), local, &reverse, false)?;
                let alignment = if local == reference.getBases() {
                    alignment
                } else {
                    self.align(reference.getBases(), &bases)?
                };
                let mut item = Haplotype::new(&bases, false)?;
                item.setAlignmentStartHapwrtRef(
                    alignment
                        .alignment_offset
                        .wrapping_add(reference.getAlignmentStartHapwrtRef()),
                );
                item.setCollapsed(collapsed);
                item.setCigar(&Self::restoredCigar(&alignment))?;
                item
            };
            new.setScore(h.getScore());
            new.setGenomeLocation(region.clone());
            new.setUniquenessValue(i as i32);
            restored.push(new);
        }
        let (representatives, groups) = Self::identicalBySequence(restored);
        let referenceIndex = representatives.iter().position(Haplotype::isReference);
        let map = newToOldAlleleIndexMap(haps.len(), groups, |&i| Some(i), |i| i.to_string())?;
        for sample in samples {
            let merged = sample.marginalize(&map, true)?;
            *sample = SampleEvidenceLikelihoods::fromEvidence(
                merged.rows().to_vec(),
                merged.evidence().to_vec(),
                merged.filteredEvidence().to_vec(),
                referenceIndex,
            )?;
        }
        Ok(Some(representatives))
    }

    // Match the insertion order of the original LinkedHashMap. A reference
    // sequence supersedes an earlier non-reference entry for the same bases.
    fn identicalBySequence(
        haps: Vec<crate::haplotype_native::Haplotype>,
    ) -> (Vec<crate::haplotype_native::Haplotype>, Vec<Vec<usize>>) {
        let mut byBases = std::collections::HashMap::<Vec<u8>, usize>::new();
        let mut reps = Vec::new();
        let mut groups: Vec<Vec<usize>> = Vec::new();
        let mut moved = None;
        for (id, h) in haps.into_iter().enumerate() {
            if let Some(&j) = byBases.get(h.getBases()) {
                groups[j].push(id);
                if h.isReference() {
                    reps[j] = h;
                    moved = Some(j);
                }
            } else {
                byBases.insert(h.getBases().to_vec(), reps.len());
                reps.push(h);
                groups.push(vec![id]);
            }
        }
        if let Some(j) = moved {
            reps[j..].rotate_left(1);
            groups[j..].rotate_left(1);
        }
        (reps, groups)
    }
    fn restoredCigar(alignment: &Alignment) -> Vec<crate::cigar_utils::CigarElement> {
        alignment
            .cigar
            .iter()
            .map(|e| {
                let op = match e.operator {
                    Operator::Match => b'M',
                    Operator::Insertion => b'I',
                    Operator::Deletion => b'D',
                    Operator::SoftClip => b'S',
                };
                operation(op, e.length as i32)
            })
            .collect()
    }
}
