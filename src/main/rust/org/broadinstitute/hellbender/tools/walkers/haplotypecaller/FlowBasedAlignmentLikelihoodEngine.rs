//! Flow-space alignment likelihoods with either an indexed region (recaller)
//! or unlocated FASTA haplotypes (raw read-by-haplotype matrix).
#![allow(non_snake_case)]
use crate::{
    allele_likelihoods_native::SampleEvidenceLikelihoods,
    failure::{Failure, HtsResult},
    flow_based_alignment_argument_collection_native::FlowBasedAlignmentArgumentCollection as Args,
    flow_based_haplotype_native::FlowBasedHaplotype,
    flow_based_read_native::FlowBasedRead,
    flow_based_read_utils_native::{getReadGroupInfo, ReadGroupInfo},
    haplotype_native::Haplotype,
    haplotype_region_walker::RegionHaplotype,
    qual_quantizer::log10,
    queryname_sam::{exception, sam_error},
    simple_interval::SimpleInterval,
    trimmed_reads_reader::TrimmedRead,
};
use ruhtsjdk::htsjdk::samtools::SAMFileHeader;
use std::collections::HashMap;

const ALIGNMENT_UNCERTAINTY: usize = 4;
pub(crate) struct FlowBasedAlignmentLikelihoodEngine {
    fbargs: Args,
    log10globalReadMismappingRate: f64,
}
enum Matrix<'a> {
    Decoded(FlowBasedRead),
    Reused(&'a FlowBasedRead),
}
struct FlowRead<'a> {
    matrix: Matrix<'a>,
    length: i32,
    start: i32,
    end: i32,
    order0: u8,
    first: usize,
    count: usize,
}

impl FlowBasedAlignmentLikelihoodEngine {
    pub fn new(fbargs: Args, log10globalReadMismappingRate: f64) -> HtsResult<Self> {
        if fbargs.flowLikelihoodParallelThreads > 32767 {
            return Err(Failure(
                3,
                format!(
                    "java.lang.IllegalArgumentException\nRust source: {}:{}",
                    file!(),
                    line!()
                ),
            ));
        }
        Ok(Self {
            fbargs,
            log10globalReadMismappingRate,
        })
    }

    fn processRead<'a>(
        &self,
        input: &'a TrimmedRead,
        groups: &mut HashMap<String, ReadGroupInfo>,
        rg: &ReadGroupInfo,
        left: i32,
        right: i32,
        reuse: bool,
    ) -> HtsResult<Option<FlowRead<'a>>> {
        let read = &input.record;
        let start = read.getAlignmentStart();
        let end = read.getAlignmentEnd().map_err(sam_error)?;
        let length = read.getReadLength();
        let trim = self.fbargs.trimToHaplotype;
        let l = if trim { (left - start).max(0) } else { 0 };
        let r = if trim { (end - right).max(0) } else { 0 };
        let processed = |matrix, offset: usize, first, count| FlowRead {
            matrix,
            length,
            start: start + l,
            end: end - r,
            order0: rg.flowOrder.as_bytes()[offset % rg.flowOrder.len()],
            first,
            count,
        };
        // TrimmedReadsReader already decoded the default matrix for this
        // region. Reuse it only for the very same cycle and clip bounds.
        if reuse {
            if let Some((f, offset)) = input.alignedFlow() {
                let own = getReadGroupInfo(groups, read, None)?;
                if own.flowOrder == rg.flowOrder && own.maxClass == rg.maxClass {
                    return Ok(Some(processed(Matrix::Reused(f), offset, 0, f.key.len())));
                }
            }
        }
        let mut f = FlowBasedRead::default();
        f.readFullFlowMatrix(read, rg, &self.fbargs.flow)?;
        let (offset, first, count) = if trim {
            let Some(offset) = f.applyAlignedBaseClipping(
                length as usize,
                l as usize,
                r as usize,
                self.fbargs.flow.fillingValue,
            )?
            else {
                return Ok(None);
            };
            (offset, 0, f.key.len())
        } else {
            let Some(first) = f.key.iter().position(|&k| k != 0) else {
                return Ok(None);
            };
            let end = f.key.iter().rposition(|&k| k != 0).unwrap() + 1;
            (first, first, end - first)
        };
        Ok(Some(processed(Matrix::Decoded(f), offset, first, count)))
    }

    pub fn computeReadLikelihoods(
        &self,
        haplotypes: &[&RegionHaplotype],
        header: &SAMFileHeader,
        reads: &[TrimmedRead],
        region: &SimpleInterval,
    ) -> HtsResult<SampleEvidenceLikelihoods> {
        let mut result = self.computeMatrix(
            header,
            reads,
            Some((region, haplotypes.first().map(|h| &h.genomeLocation))),
            haplotypes,
            |hap, order| FlowBasedHaplotype::new(hap, order),
        )?;
        result.normalizeLikelihoods(self.log10globalReadMismappingRate, true)?;
        Ok(result)
    }

    /// computeReadLikelihoods(..., filterPoorly=false, normalizeLikelihoods=false).
    pub fn computeReadLikelihoodsForFasta(
        &self,
        haplotypes: &[Haplotype],
        header: &SAMFileHeader,
        reads: &[TrimmedRead],
    ) -> HtsResult<SampleEvidenceLikelihoods> {
        self.computeMatrix(header, reads, None, haplotypes, |hap, order| {
            FlowBasedHaplotype::fromBases(hap.getBases(), order)
        })
    }

    fn computeMatrix<T>(
        &self,
        header: &SAMFileHeader,
        reads: &[TrimmedRead],
        bounds: Option<(&SimpleInterval, Option<&SimpleInterval>)>,
        haplotypes: &[T],
        convert: impl Fn(&T, &str) -> HtsResult<FlowBasedHaplotype>,
    ) -> HtsResult<SampleEvidenceLikelihoods> {
        let mut groups = HashMap::new();
        let rg = Self::readGroupInfo(&self.fbargs, &mut groups, reads.first(), header)?;
        let (left, right, reuse) = if let Some((region, first)) = bounds {
            let first = first.ok_or_else(|| {
                exception(
                    "java.lang.IndexOutOfBoundsException",
                    "Index 0 out of bounds for length 0",
                )
            })?;
            let reuse = self.fbargs.reuseReaderMatrix
                && self.fbargs.trimToHaplotype
                && first.getStart() == region.getStart()
                && first.getEnd() == region.getEnd();
            (first.getStart(), first.getEnd(), reuse)
        } else {
            debug_assert!(self.fbargs.exactMatching && !self.fbargs.trimToHaplotype);
            (0, 0, false)
        };
        let processed = reads
            .iter()
            .map(|r| self.processRead(r, &mut groups, &rg, left, right, reuse))
            .collect::<HtsResult<Vec<_>>>()?;
        let n = self.fbargs.flowLikelihoodParallelThreads.max(1) as usize;
        let mut values = Vec::with_capacity(haplotypes.len());
        for source in haplotypes {
            let hap = convert(source, &rg.flowOrder)?;
            let mut row = vec![f64::NEG_INFINITY; reads.len()];
            let calculate = |out: &mut [f64], offset: usize| {
                for (v, r) in out.iter_mut().zip(&processed[offset..]) {
                    if let Some(r) = r {
                        *v = if self.fbargs.exactMatching {
                            self.haplotypeReadMatchingExactLength(&hap, r)
                        } else {
                            self.haplotypeReadMatching(&hap, r)
                        };
                    }
                }
            };
            if n == 1 || row.len() < 2 {
                calculate(&mut row, 0);
            } else {
                let chunk = row.len().div_ceil(n);
                std::thread::scope(|s| {
                    for (i, slice) in row.chunks_mut(chunk).enumerate() {
                        s.spawn(move || calculate(slice, i * chunk));
                    }
                });
            }
            values.push(row);
        }
        SampleEvidenceLikelihoods::new(values, reads.len(), None)
    }

    fn haplotypeReadMatching(&self, h: &FlowBasedHaplotype, r: &FlowRead<'_>) -> f64 {
        let start = h.readIndex(r.start);
        let end = h.readIndex(r.end);
        let uncertainty = (r.length - (end - start)).max(0);
        let left = (start - uncertainty).max(0);
        let right = (h.length - end - 1 - uncertainty).max(0);
        if left >= h.length || right >= h.length {
            return f64::NEG_INFINITY;
        }
        let l = h.findLeftClipping(left);
        let t = h.findRightClipping(right);
        if l >= h.key.len() || t >= h.key.len() {
            return f64::NEG_INFINITY;
        }
        self.flowLikelihoodScore(
            h,
            r,
            l.saturating_sub(ALIGNMENT_UNCERTAINTY),
            h.key.len() - t.saturating_sub(ALIGNMENT_UNCERTAINTY),
        )
    }

    fn haplotypeReadMatchingExactLength(&self, h: &FlowBasedHaplotype, r: &FlowRead<'_>) -> f64 {
        self.flowLikelihoodScore(h, r, 0, h.key.len())
    }

    fn flowLikelihoodScore(
        &self,
        h: &FlowBasedHaplotype,
        r: &FlowRead<'_>,
        left: usize,
        right: usize,
    ) -> f64 {
        let mut best = f64::NEG_INFINITY;
        if right.saturating_sub(left) < r.count {
            return best;
        }
        let first = h.flowOrderArray[left..right]
            .iter()
            .position(|&base| base == r.order0)
            .unwrap_or(0);
        let matrix = match &r.matrix {
            Matrix::Decoded(f) => f,
            Matrix::Reused(f) => *f,
        };
        let fast = self.fbargs.flowLikelihoodOptimizedComp;
        for s in (left + first..=right - r.count).step_by(ALIGNMENT_UNCERTAINTY) {
            let mut sum = 0.;
            for (i, k) in h.key[s..s + r.count].iter().enumerate() {
                // alignedProb applies getProb's maxHmer clamp.
                let p = matrix
                    .alignedProb(r.first + i, (k & 255) as usize)
                    .expect("valid flow column");
                // Precision.equals(p,c) allows one ULP around each common probability.
                let normalized = if fast && p.to_bits().abs_diff(0.988f64.to_bits()) <= 1 {
                    0.988
                } else if fast && p.to_bits().abs_diff(0.001f64.to_bits()) <= 1 {
                    0.001
                } else {
                    p
                };
                sum += log10(normalized);
                if fast && sum < best {
                    break;
                }
            }
            if sum > best {
                best = sum;
            }
        }
        best
    }
}

impl FlowBasedAlignmentLikelihoodEngine {
    pub(crate) fn readGroupInfo(
        fbargs: &Args,
        groups: &mut HashMap<String, ReadGroupInfo>,
        first: Option<&TrimmedRead>,
        header: &SAMFileHeader,
    ) -> HtsResult<ReadGroupInfo> {
        let cycle = fbargs.flowOrderCycleLength;
        let (order, maxClass, mods) = if let Some(input) = first {
            let group =
                getReadGroupInfo(groups, &input.record, fbargs.flow.flowMatrixMods.as_deref())?;
            (group.flowOrder.as_str(), group.maxClass, group.mods.clone())
        } else {
            let order = header
                .getReadGroups()
                .iter()
                .filter_map(|rg| rg.getFlowOrder())
                .find(|s| s.len() as i32 >= cycle)
                .ok_or_else(|| {
                    exception(
                        "org.broadinstitute.hellbender.exceptions.GATKException",
                        "Unable to perform flow based operations without the flow order",
                    )
                })?;
            (order, 0, Vec::new())
        };
        let flowOrder = order
            .get(..cycle as usize)
            .ok_or_else(|| {
                exception(
                    "java.lang.StringIndexOutOfBoundsException",
                    format!("begin 0, end {cycle}, length {}", order.len()),
                )
            })?
            .to_owned();
        Ok(ReadGroupInfo {
            flowOrder,
            maxClass,
            mods,
        })
    }
}
