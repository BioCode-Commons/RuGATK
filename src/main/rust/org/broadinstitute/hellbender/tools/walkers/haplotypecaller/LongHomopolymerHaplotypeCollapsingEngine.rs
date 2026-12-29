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
        self.collapseBases(&mut expanded);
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
                self.uncollapseSingleHaplotype(&hap.bases, reference, &reverse)?;
            let cigar = alignment
                .cigar
                .into_iter()
                .map(|e| {
                    let op = match e.operator {
                        Operator::Match => b'M',
                        Operator::Insertion => b'I',
                        Operator::Deletion => b'D',
                        Operator::SoftClip => b'S',
                    };
                    operation(op, e.length as i32)
                })
                .collect();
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
