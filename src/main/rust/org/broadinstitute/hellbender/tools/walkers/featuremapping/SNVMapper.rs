//! GATK 4.7 SNVMapper.
#![allow(non_snake_case)]
use super::{
    args::FlowFeatureMapperArgumentCollection,
    mapper::{FeatureMapper, FilterStatus},
    MappedFeature, ReadContext,
};
use crate::{
    failure::HtsResult,
    queryname_sam::{exception, sam_error},
};
use ruhtsjdk::htsjdk::samtools::CigarOperator;
use std::rc::Rc;

pub(super) struct SNVMapper {
    surroundBefore: usize,
    surroundAfter: usize,
    minCigarElementLength: usize,
    smqSize: Option<i32>,
    smqSizeMean: Option<i32>,
    ignoreSurround: bool,
    spanBefore: usize,
    pub(super) spanAfter: usize,
    reportAllAlts: bool,
}

// Levenshtein distance on single-byte bases, keeping only the preceding row.
fn levDistance(mut a: &[u8], mut b: &[u8]) -> usize {
    let common = a.iter().zip(b).take_while(|(x, y)| x == y).count();
    a = &a[common..];
    b = &b[common..];
    let suffix = a
        .iter()
        .rev()
        .zip(b.iter().rev())
        .take_while(|(x, y)| x == y)
        .count();
    a = &a[..a.len() - suffix];
    b = &b[..b.len() - suffix];
    if a.is_empty() || b.is_empty() {
        return a.len() + b.len();
    }
    if b.len() > a.len() {
        return levDistance(b, a);
    }
    let mut row: Vec<usize> = (0..=b.len()).collect();
    for (i, x) in a.iter().enumerate() {
        let mut prev = i;
        row[0] = i + 1;
        for (j, y) in b.iter().enumerate() {
            let old = row[j + 1];
            row[j + 1] = (prev + usize::from(x != y)).min(1 + row[j].min(old));
            prev = old;
        }
    }
    row[b.len()]
}
impl SNVMapper {
    pub(super) fn new(fmArgs: &FlowFeatureMapperArgumentCollection) -> Self {
        let surroundBefore = fmArgs.snvIdenticalBases;
        let surroundAfter = if fmArgs.snvIdenticalBasesAfter != 0 {
            fmArgs.snvIdenticalBasesAfter
        } else {
            surroundBefore
        };
        let ignoreSurround = fmArgs.reportAllAlts || fmArgs.tagBasesWithAdjacentRefDiff;
        let (spanBefore, spanAfter) = if ignoreSurround {
            (0, 0)
        } else {
            (surroundBefore, surroundAfter)
        };
        Self {
            surroundBefore,
            surroundAfter,
            minCigarElementLength: spanBefore + 1 + spanAfter,
            ignoreSurround,
            spanBefore,
            spanAfter,
            smqSize: fmArgs.surroundingMediaQualitySize,
            smqSizeMean: fmArgs.surroundingMeanQualitySize,
            reportAllAlts: fmArgs.reportAllAlts,
        }
    }
    fn surrounded(&self, bases: &[u8], reference: &[u8], r: usize, s: usize) -> bool {
        let l = self.surroundBefore;
        let h = self.surroundAfter;
        r >= l
            && s >= l
            && r + h < bases.len()
            && s + h < reference.len()
            && bases[r - l..r] == reference[s - l..s]
            && bases[r + 1..=r + h] == reference[s + 1..=s + h]
    }
    fn calcSmq(quals: &[u8], from: i32, to: i32, median: bool) -> HtsResult<i32> {
        let from = from.clamp(0, quals.len() as i32) as usize;
        let to = (to - 1).clamp(0, quals.len() as i32) as usize;
        if from > to {
            return Err(exception(
                "org.broadinstitute.hellbender.exceptions.GATKException",
                "invalid qualities range: from > to",
            ));
        }
        // Java's copyOfRange pads with a zero when to equals length.
        let range = (from..=to).map(|i| quals.get(i).copied().unwrap_or(0) as i8 as i32);
        Ok(if median {
            let mut values: Vec<_> = range.collect();
            values.sort_unstable();
            (values[(values.len() - 1) / 2] + values[values.len() / 2]) / 2
        } else {
            range.sum::<i32>() / (to + 1 - from) as i32
        })
    }
}

impl FeatureMapper for SNVMapper {
    fn forEachOnRead(&self, context: &Rc<ReadContext>) -> HtsResult<Vec<MappedFeature>> {
        let read = &context.read;
        let bases = read.getReadBases().unwrap_or_default();
        let reference = &context.reference;
        let cigar = read.getCigar().map_err(sam_error)?.getCigarElements();
        let left = cigar
            .iter()
            .find(|c| c.getOperator() != CigarOperator::H)
            .filter(|c| c.getOperator() == CigarOperator::S)
            .map_or(0, |c| c.getLength() as usize);
        let right = cigar
            .iter()
            .rev()
            .find(|c| c.getOperator() != CigarOperator::H)
            .filter(|c| c.getOperator() == CigarOperator::S)
            .map_or(0, |c| c.getLength() as usize);
        let hardLength = read.getUnclippedEnd().map_err(sam_error)?
            - read.getUnclippedStart().map_err(sam_error)?
            + 1;
        let reverse = read.getReadNegativeStrandFlag();
        let mut quals = read.getBaseQualities().unwrap_or_default();
        let reversed;
        if reverse && (self.smqSize.is_some() || self.smqSizeMean.is_some()) {
            reversed = quals.iter().rev().copied().collect::<Vec<_>>();
            quals = &reversed
        }
        let mut features = Vec::new();
        let (mut nonIdentMBases, mut readOfs, mut refOfs) = (0, 0, 0);
        for c in cigar {
            let op = c.getOperator();
            let n = c.getLength() as usize;
            if op.consumesReadBases() && op.consumesReferenceBases() {
                if refOfs + n > reference.len() || readOfs + n > bases.len() {
                    let len = if refOfs + n > reference.len() {
                        reference.len()
                    } else {
                        bases.len()
                    };
                    return Err(exception(
                        "java.lang.ArrayIndexOutOfBoundsException",
                        format!("Index {len} out of bounds for length {len}"),
                    ));
                }
                for ofs in 0..n {
                    let r = readOfs + ofs;
                    let s = refOfs + ofs;
                    if reference[s] == b'N' {
                        continue;
                    }
                    if bases[r] != reference[s] {
                        nonIdentMBases += 1
                    } else if !self.reportAllAlts {
                        continue;
                    }
                    if n < self.minCigarElementLength
                        || ofs < self.spanBefore
                        || ofs >= n - self.spanAfter
                    {
                        continue;
                    }
                    let surrounded = self.surrounded(bases, reference, r, s);
                    if !self.ignoreSurround && !surrounded {
                        continue;
                    }
                    let index = if reverse {
                        hardLength - r as i32
                    } else {
                        r as i32
                    };
                    let smq = |size: Option<i32>, median: bool| -> HtsResult<Option<[i32; 2]>> {
                        size.map(|n| {
                            let left = Self::calcSmq(quals, index - 1 - n, index - 1, median)?;
                            let right = Self::calcSmq(quals, index + 1, index + 1 + n, median)?;
                            Ok(if reverse {
                                [right, left]
                            } else {
                                [left, right]
                            })
                        })
                        .transpose()
                    };
                    features.push(MappedFeature {
                        rc: Rc::clone(context),
                        readBasesOffset: r,
                        refBase: reference[s],
                        start: context.start + s as i32,
                        index,
                        adjacentRefDiff: !surrounded,
                        score: 0.,
                        scoreForBase: None,
                        nonIdentMBasesOnRead: 0,
                        featuresOnRead: 0,
                        refEditDistance: 0,
                        median: smq(self.smqSize, true)?,
                        mean: smq(self.smqSizeMean, false)?,
                    });
                }
            }
            if op.consumesReadBases() {
                readOfs += n
            }
            if op.consumesReferenceBases() {
                refOfs += n
            }
        }
        let count = features.len() as i32;
        if count != 0 {
            let clipped = bases
                .get(left..bases.len().saturating_sub(right))
                .ok_or_else(|| {
                    exception("java.lang.IllegalArgumentException", "invalid clipped read")
                })?;
            let distance = levDistance(clipped, reference);
            for f in &mut features {
                f.featuresOnRead = count;
                f.nonIdentMBasesOnRead = nonIdentMBases;
                f.refEditDistance = distance as i32;
            }
        }
        Ok(features)
    }
    fn noFeatureButFilterAt(&self, ctx: &ReadContext, start: i32) -> HtsResult<FilterStatus> {
        let read = &ctx.read;
        let bases = read.getReadBases().unwrap_or_default();
        let mut r = 0;
        let mut s = 0;
        let target = (start - ctx.start) as usize;
        for c in read.getCigar().map_err(sam_error)?.getCigarElements() {
            let op = c.getOperator();
            let n = c.getLength() as usize;
            if (s..s + n).contains(&target)
                && n >= self.minCigarElementLength
                && op.consumesReadBases()
                && op.consumesReferenceBases()
            {
                if target < s + self.spanBefore || target >= s + n - self.spanAfter {
                    return Ok(FilterStatus::Filtered);
                }
                r += target - s;
                s = target;
                if !self.surrounded(bases, &ctx.reference, r, s) {
                    continue;
                }
                return Ok(if bases[r] == ctx.reference[s] {
                    FilterStatus::NoFeatureAndFiltered
                } else {
                    FilterStatus::Filtered
                });
            }
            if op.consumesReadBases() {
                r += n
            }
            if op.consumesReferenceBases() {
                s += n
            }
        }
        Ok(FilterStatus::None)
    }
}
