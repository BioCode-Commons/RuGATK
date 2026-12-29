//! Native counterpart of the GATK 4.7 tp/t0 flow matrix constructor.
//! Respect boundary spreading except when disabled by the active walker.
//! Quality walkers retain adjacent homopolymer counts only. FlowFeatureMapper
//! instead needs random access to the filtered columns during scoring.
#![allow(non_snake_case)]
use crate::flow_based_argument_collection_native::FlowBasedArgumentCollection;
use crate::{
    failure::HtsResult, flow_based_key_codec::baseArrayToKey,
    flow_based_read_utils_native::ReadGroupInfo, quality_utils_bqsr::ERROR_PROB,
    queryname_sam::exception,
};
use ruhtsjdk::htsjdk::samtools::SAMRecord;
use rupicard_jdk::java::lang::math::max_f64;

#[derive(Default)]
pub(crate) struct FlowBasedRead {
    pub key: Vec<i32>,
    pub bands: Vec<[f64; 3]>,
    matrix: Vec<f64>,
    column: Vec<f64>,
    scratch: Vec<f64>,
}
fn estimateMinErrorProb(quals: &[u8]) -> f64 {
    let max = quals.iter().copied().max().unwrap_or(0);
    ERROR_PROB[if max == 0 { 40 } else { max as usize }]
}

fn parseSingleHmer(col: &mut [f64], quals: &[u8], tp: &[u8], p: f64) {
    let max = col.len() as i32 - 1;
    for (&q, &value) in quals.iter().zip(tp) {
        if value == 0 {
            continue;
        }
        let loc = (quals.len() as i32 + value as i8 as i32).clamp(0, max) as usize;
        if col[loc] == p {
            col[loc] = ERROR_PROB[q as usize]
        } else {
            col[loc] += ERROR_PROB[q as usize]
        }
    }
}

fn parseZeroQuals(col: &mut [f64], t0: &[u8], ofs: usize, total: f64) {
    if ofs > 0 && ofs < t0.len() {
        let mut prob = ERROR_PROB[(t0[ofs - 1].max(t0[ofs]) - b'!') as usize];
        if prob <= total * 3.0 {
            prob = 0.0
        }
        col[1] = max_f64(col[1], prob);
    }
}

fn applyFilteringFlowMatrix(
    col: &mut [f64],
    tmp: &mut Vec<f64>,
    k: usize,
    p: f64,
    args: &FlowBasedArgumentCollection,
) -> HtsResult<()> {
    let max = col.len() - 1;
    if args.disallowLargerProbs {
        for v in col.iter_mut() {
            if *v > 1.0 {
                *v = 1.0
            }
        }
    }
    if args.removeLongerThanOneIndels {
        for (i, v) in col.iter_mut().enumerate() {
            if i.abs_diff(k) > 1 {
                *v = p
            }
        }
    }
    if args.removeOneToZeroProbs && k == 0 {
        col[1..].fill(p)
    }
    if args.lumpProbs {
        for i in 0..max {
            if col[i] <= p {
                continue;
            }
            let dst = if i + 1 < k {
                k - 1
            } else if i > k + 1 {
                k + 1
            } else {
                continue;
            };
            if dst > max {
                return Err(outOfBounds(dst as i32, col.len()));
            }
            col[dst] += col[i];
            col[i] = p;
        }
    }
    let threshold = p * 3.0;
    for (i, v) in col[..max].iter_mut().enumerate() {
        if *v <= threshold && i != k {
            *v = p
        }
    }
    if k > 1 && k < max {
        if args.symmetricIndels {
            let prob = (col[k - 1] + col[k + 1]) / 2.0;
            col[k - 1] = prob;
            col[k + 1] = prob;
        }
        if args.onlyInsOrDel && col[k - 1] > p && col[k + 1] > p {
            let fix = if col[k - 1] > col[k + 1] {
                k + 1
            } else {
                k - 1
            };
            col[fix] = p;
        }
    }
    if args.retainMaxNProbs {
        tmp.clear();
        tmp.extend_from_slice(&col[..max]);
        let idx = ((k + 1) / 2).min(max - 1);
        let limit = *tmp.select_nth_unstable_by(idx, |a, b| b.total_cmp(a)).1;
        for v in &mut col[..max] {
            if *v < limit {
                *v = p
            }
        }
    }
    Ok(())
}
fn outOfBounds(index: i32, len: usize) -> crate::failure::Failure {
    exception(
        "java.lang.ArrayIndexOutOfBoundsException",
        format!("Index {index} out of bounds for length {len}"),
    )
}
fn implementMatrixMods(col: &mut [f64], mods: &[(usize, i32)]) -> HtsResult<()> {
    for &(src, dst) in mods {
        if dst as usize >= col.len() {
            return Err(outOfBounds(dst, col.len()));
        }
        let dst = dst as usize;
        if col[src] > col[dst] {
            col[dst] = col[src]
        }
        if src > dst {
            col[src] = 0.0
        }
    }
    Ok(())
}
fn getProb(col: &[f64], n: usize) -> f64 {
    col[n.min(col.len() - 1)].min(1.0)
}
impl FlowBasedRead {
    pub(crate) fn readFlowMatrix(
        &mut self,
        read: &SAMRecord,
        rg: &ReadGroupInfo,
        args: &FlowBasedArgumentCollection,
        min: f64,
    ) -> HtsResult<()> {
        self.readFlowMatrixImpl::<false>(read, rg, args, min)
    }
    pub(crate) fn readFullFlowMatrix(
        &mut self,
        read: &SAMRecord,
        rg: &ReadGroupInfo,
        args: &FlowBasedArgumentCollection,
    ) -> HtsResult<()> {
        self.readFlowMatrixImpl::<true>(read, rg, args, 0.0)
    }
    fn readFlowMatrixImpl<const FULL: bool>(
        &mut self,
        read: &SAMRecord,
        rg: &ReadGroupInfo,
        args: &FlowBasedArgumentCollection,
        min: f64,
    ) -> HtsResult<()> {
        let bases = read.getReadBases().unwrap_or_default();
        self.key = baseArrayToKey(bases, &rg.flowOrder)?;
        let max = rg.maxClass;
        let quals = read.getBaseQualities().unwrap_or_default();
        let tp = read
            .getSignedByteArrayAttribute("tp")
            .map_err(|e| exception(e.className(), e))?
            .ok_or_else(|| {
                exception(
                    "org.broadinstitute.hellbender.exceptions.GATKException",
                    "read missing flow matrix attribute: tp",
                )
            })?
            .toVec();
        let t0 = read
            .getStringAttribute("t0")
            .map_err(|e| exception(e.className(), e))?
            .map(str::as_bytes);
        if t0.is_some_and(|x| x.iter().any(|b| !(b'!'..=b'~').contains(b)))
            || quals.iter().any(|&v| v > 93)
        {
            return Err(exception(
                "java.lang.IllegalArgumentException",
                "Invalid phred score",
            ));
        }
        let t0 = t0.filter(|_| args.useT0Tag);
        if t0.is_some_and(|v| v.len() != tp.len()) {
            return Err(exception(
                "org.broadinstitute.hellbender.exceptions.GATKException",
                format!(
                    "Illegal read len(t0)!=len(qual): {}",
                    read.getReadName().unwrap_or("null")
                ),
            ));
        }
        if bases.len() > quals.len().min(tp.len()) {
            let n = quals.len().min(tp.len());
            return Err(outOfBounds(n as i32, n));
        }
        let (total, p) = if args.fillingValue == 0.0 {
            let total = estimateMinErrorProb(quals);
            (total, total / max as f64)
        } else {
            (args.fillingValue, args.fillingValue)
        };
        self.bands.clear();
        self.matrix.clear();
        if FULL {
            self.matrix
                .try_reserve(self.key.len().saturating_mul(max + 1))
                .map_err(|_| exception("java.lang.OutOfMemoryError", "flow matrix"))?;
        } else {
            self.bands.reserve(self.key.len());
        }
        self.column.resize(max + 1, p);
        let mut ofs = 0;
        let (left, right) = if !args.keepBoundaryFlows {
            use crate::{cigar_utils::countClippedBases, queryname_sam::sam_error, tail::Tail};
            use ruhtsjdk::htsjdk::samtools::CigarOperator;
            let free = |tail| -> HtsResult<bool> {
                if read.getReadUnmappedFlag() {
                    return Ok(true);
                }
                let n =
                    countClippedBases(read.getCigar().map_err(sam_error)?, tail, CigarOperator::H)
                        .map_err(|_| {
                            exception(
                                "java.lang.IllegalArgumentException",
                                "cigar is empty or completely clipped.",
                            )
                        })?;
                Ok(n == 0)
            };
            (
                if free(Tail::LEFT)? {
                    self.key.iter().position(|&k| k != 0)
                } else {
                    None
                },
                if free(Tail::RIGHT)? {
                    self.key.iter().rposition(|&k| k != 0)
                } else {
                    None
                },
            )
        } else {
            (None, None)
        };
        for (flow, &run) in self.key.iter().enumerate() {
            let k = run as usize;
            let col = &mut self.column;
            col.fill(p);
            if k > 0 {
                parseSingleHmer(col, &quals[ofs..ofs + k], &tp[ofs..ofs + k], p)
            } else if let Some(values) = t0 {
                parseZeroQuals(col, values, ofs, total)
            }
            // GATK excludes the last cell when summing errors.
            let mut sum = 0.0;
            for &v in &col[..max] {
                sum += v
            }
            col[k.min(max)] = max_f64(0.1, 1.0 - sum);
            applyFilteringFlowMatrix(col, &mut self.scratch, k, p, args)?;
            implementMatrixMods(col, &rg.mods)?;
            for boundary in [left, right] {
                if boundary == Some(flow) && k <= max {
                    let mut sum = 0.0;
                    for &v in &col[k..] {
                        sum += v
                    }
                    let fill = max_f64(sum / (max - k + 1) as f64, p);
                    col[k..].fill(fill);
                }
            }
            if FULL {
                self.matrix.extend_from_slice(col);
                ofs += k;
                continue;
            }
            self.bands.push([
                if k > 0 {
                    max_f64(getProb(col, k - 1), min)
                } else {
                    min
                },
                max_f64(getProb(col, k), min),
                if k < max {
                    max_f64(getProb(col, k + 1), min)
                } else {
                    min
                },
            ]);
            ofs += k;
        }
        Ok(())
    }
}

// Non-destructive view of applyBaseClipping(..., false). Each feature can
// have different clip points; the filtered matrix is shared across a read.
pub(crate) struct ClippedRead<'a> {
    matrix: &'a [f64],
    pub start: usize,
    pub end: usize,
    pub max_hmer: usize,
    left: usize,
    right: usize,
}
impl FlowBasedRead {
    pub(crate) fn asUnclipped(&self) -> ClippedRead<'_> {
        ClippedRead {
            matrix: &self.matrix,
            start: 0,
            end: self.key.len(),
            max_hmer: self.column.len() - 1,
            left: 0,
            right: 0,
        }
    }
    pub(crate) fn applyBaseClipping(
        &self,
        read_len: usize,
        clipLeftBase: usize,
        clipRightBase: usize,
        minimalReadLength: usize,
    ) -> HtsResult<Option<ClippedRead<'_>>> {
        if read_len
            .saturating_sub(clipLeftBase)
            .saturating_sub(clipRightBase)
            < minimalReadLength
        {
            return Ok(None);
        }
        fn find(mut bases: usize, key: impl Iterator<Item = i32>) -> (usize, usize) {
            for (i, n) in key.enumerate() {
                if bases < n as usize {
                    return (i, bases);
                }
                bases -= n as usize;
            }
            (0, 0)
        }
        let (start, left) = find(clipLeftBase, self.key.iter().copied());
        let (back, right) = find(clipRightBase, self.key.iter().rev().copied());
        let width = self.column.len();
        if left > width || right > width {
            return Err(exception(
                "java.lang.IllegalStateException",
                format!(
                    "Weird read clip calculated: left/right/maxHmer+2 {left}/{right}/{}",
                    width + 1
                ),
            ));
        }
        Ok(Some(ClippedRead {
            matrix: &self.matrix,
            start,
            end: self.key.len() - back,
            max_hmer: width - 1,
            left,
            right,
        }))
    }
}
impl ClippedRead<'_> {
    pub(crate) fn getProb(&self, flow: usize, hmer: usize) -> f64 {
        let mut row = hmer.min(self.max_hmer);
        if flow == self.start {
            row += self.left
        }
        if flow + 1 == self.end {
            row += self.right
        }
        if row > self.max_hmer {
            return 0.0;
        }
        self.matrix[flow * (self.max_hmer + 1) + row].min(1.0)
    }
}
impl FlowBasedRead {
    pub(crate) fn alignedProb(&self, flow: usize, hmer: usize) -> Option<f64> {
        let width = self.column.len();
        if flow >= self.key.len() || width == 0 {
            return None;
        }
        self.matrix
            .get(flow * width + hmer.min(width - 1))
            .map(|&x| x.min(1.))
    }
    /// The tp matrix already follows reference direction. The concatenation
    /// of applyAlignment and applyBaseClipping(..., true) drops zero runs at
    /// both ends, shifts the boundary calls and spreads their probabilities.
    pub(crate) fn applyAlignedBaseClipping(
        &mut self,
        read_len: usize,
        leftBases: usize,
        rightBases: usize,
        floor: f64,
    ) -> HtsResult<Option<usize>> {
        let Some(view) = self.applyBaseClipping(read_len, leftBases, rightBases, 10)? else {
            return Ok(None);
        };
        let (first, end, left, right, width) = (
            view.start,
            view.end,
            view.left,
            view.right,
            view.max_hmer + 1,
        );
        if first >= end {
            return Ok(None);
        }
        self.key.copy_within(first..end, 0);
        self.key.truncate(end - first);
        self.matrix.copy_within(first * width..end * width, 0);
        self.matrix.truncate((end - first) * width);
        let boundary = [(0, left), (end - first - 1, right)];
        for (flow, shift) in boundary {
            self.key[flow] -= shift as i32;
            let col = &mut self.matrix[flow * width..(flow + 1) * width];
            col.copy_within(shift.., 0);
            col[width - shift..].fill(0.);
        }
        for (flow, _) in boundary {
            let run = self.key[flow] as usize;
            if run >= width {
                continue;
            }
            let tail = &mut self.matrix[flow * width + run..(flow + 1) * width];
            let sum = tail.iter().fold(0.0, |a, &b| a + b);
            let fill = max_f64(sum / tail.len() as f64, floor);
            tail.fill(fill);
        }
        Ok(Some(first))
    }
}
