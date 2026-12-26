//! GATK 4.7.0.0 BAQ, RECALCULATE + ADD_TAG path used by BaseRecalibrator.
//! Keep the Java forward/backward recurrence order and its Phred rounding.
#![allow(non_snake_case)]
use crate::{
    failure::{Failure, HtsResult},
    quality_utils_bqsr::ERROR_PROB,
    queryname_sam::{exception, sam_error},
    reference_context_native::ReferenceContext,
};
use ruhtsjdk::htsjdk::samtools::{CigarOperator, SAMRecord};
pub(crate) const DEFAULT_GOP: f64 = 40.0;
const DEFAULT_BANDWIDTH: usize = 7;
const EM: f64 = 0.33333333333;
const EI: f64 = 0.25;
const MIN_BASE_QUAL: u8 = 4;
const BAQ_TAG: &str = "BQ";
fn convertFromPhredScale(x: f64) -> f64 {
    if (0.0..=93.0).contains(&x) && x.fract() == 0.0 {
        ERROR_PROB[x as usize]
    } else {
        rupicard_core::picard::fingerprint::haplotype_probabilities_using_log_likelihoods::probability_pow10(-x/10.)
    }
}
fn natural_log(x: f64) -> f64 {
    #[cfg(target_arch = "x86_64")]
    {
        rupicard_jdk::java::lang::math::log_with_reciprocal(
            x,
            crate::math_utils_native::reciprocalEstimate,
        )
    }
    #[cfg(not(target_arch = "x86_64"))]
    {
        x.ln()
    }
}
#[inline]
fn calcEpsilon(reference: u8, read: u8, quality: u8) -> f64 {
    // Equivalent to EPSILONS[ref][read][quality], without allocating
    // a 256 by 256 by 94 table for the three possible emission values.
    let r = reference.to_ascii_uppercase();
    let q = read.to_ascii_uppercase();
    if !matches!(r, b'A' | b'C' | b'G' | b'T') || !matches!(q, b'A' | b'C' | b'G' | b'T') {
        return 1.0;
    }
    let p = ERROR_PROB[quality.max(MIN_BASE_QUAL) as usize];
    if r == q {
        1. - p
    } else {
        p * EM
    }
}
#[inline]
fn set_u(b: usize, i: usize, k: usize) -> usize {
    (k + 1 - i.saturating_sub(b)) * 3
}
fn stateIsIndel(state: i32) -> bool {
    state & 3 != 0
}
fn stateAlignedPosition(state: i32) -> i32 {
    state >> 2
}
fn capBaseByBAQ(oq: u8, bq: u8, state: i32, expectedPos: i32) -> u8 {
    if stateIsIndel(state) || stateAlignedPosition(state) != expectedPos {
        MIN_BASE_QUAL
    } else {
        oq.min(bq)
    }
}
fn invalid(message: impl std::fmt::Display) -> Failure {
    exception(
        "org.broadinstitute.hellbender.exceptions.GATKException",
        message,
    )
}
#[derive(Default)]
pub(crate) struct BAQ {
    cd: f64,
    f: Vec<f64>,
    b: Vec<f64>,
    s: Vec<f64>,
    state: Vec<i32>,
    bq: Vec<u8>,
    tag: Vec<u8>,
}
impl BAQ {
    pub(crate) fn new(gapOpenPenalty: f64) -> Self {
        Self {
            cd: convertFromPhredScale(gapOpenPenalty),
            ..Self::default()
        }
    }
    // Use a flat, row-major band with two padding triplets. Reuse storage
    // across reads, clearing the band including both padding triplets.
    fn hmm_glocal(
        &mut self,
        reference: &[u8],
        query: &[u8],
        qstart: usize,
        l_query: usize,
        quals: &[u8],
    ) -> HtsResult<()> {
        if query.len() != quals.len() {
            return Err(invalid("BUG: read sequence length != qual length"));
        }
        if l_query == 0 || qstart.saturating_add(l_query) > query.len() {
            return Err(invalid("Invalid query range for BAQ"));
        }
        let l_ref = reference.len();
        if l_ref == 0 {
            return Err(invalid("Empty BAQ reference window"));
        }
        if let Some(&q) = quals[qstart..qstart + l_query].iter().find(|&&q| q > 93) {
            return Err(exception(
                "java.lang.ArrayIndexOutOfBoundsException",
                format!("Index {} out of bounds for length 94", q as i8),
            ));
        }
        let bw = l_ref
            .max(l_query)
            .min(DEFAULT_BANDWIDTH)
            .max(l_ref.abs_diff(l_query));
        let width = (2 * bw + 1) * 3 + 6;
        let cells = (l_query + 1)
            .checked_mul(width)
            .ok_or("BAQ window too large")?;
        for matrix in [&mut self.f, &mut self.b] {
            matrix.clear();
            matrix
                .try_reserve(cells)
                .map_err(|_| exception("java.lang.OutOfMemoryError", "Java heap space"))?;
            matrix.resize(cells, 0.);
        }
        self.s.resize(l_query + 2, 0.);
        self.state.resize(query.len(), 0);
        self.bq.resize(query.len(), 0);
        let f = &mut self.f;
        let b = &mut self.b;
        let s = &mut self.s;
        let cd = self.cd;
        let ce = 0.1;
        let sM = 1. / (2 * l_query + 2) as f64;
        let sI = sM;
        let bM = (1. - cd) / l_ref as f64;
        let bI = cd / l_ref as f64;
        let m = [
            (1. - cd - cd) * (1. - sM),
            cd * (1. - sM),
            cd * (1. - sM),
            (1. - ce) * (1. - sI),
            ce * (1. - sI),
            0.,
            1. - ce,
            0.,
            ce,
        ];
        let bounds = |i: usize| (i.saturating_sub(bw).max(1), l_ref.min(i + bw));
        let u = |i: usize, k: usize| i * width + set_u(bw, i, k);
        // Forward pass. The first row divides by the sum. The remaining
        // rows multiply by the reciprocal, which can differ by one ULP.
        f[u(0, 0)] = 1.;
        s[0] = 1.;
        let (_, end) = bounds(1);
        let mut sum = 0.;
        for k in 1..=end {
            let p = u(1, k);
            let e = calcEpsilon(reference[k - 1], query[qstart], quals[qstart]);
            f[p] = e * bM;
            f[p + 1] = EI * bI;
            sum += f[p] + f[p + 1];
        }
        s[1] = sum;
        for x in &mut f[u(1, 1)..=u(1, end) + 2] {
            *x /= sum;
        }
        for i in 2..=l_query {
            let (beg, end) = bounds(i);
            let mut sum = 0.;
            for k in beg..=end {
                let p = u(i, k);
                let v11 = u(i - 1, k - 1);
                let v10 = u(i - 1, k);
                let v01 = u(i, k - 1);
                let e = calcEpsilon(
                    reference[k - 1],
                    query[qstart + i - 1],
                    quals[qstart + i - 1],
                );
                f[p] = e * (m[0] * f[v11] + m[3] * f[v11 + 1] + m[6] * f[v11 + 2]);
                f[p + 1] = EI * (m[1] * f[v10] + m[4] * f[v10 + 1]);
                f[p + 2] = m[2] * f[v01] + m[8] * f[v01 + 2];
                sum += f[p] + f[p + 1] + f[p + 2];
            }
            s[i] = sum;
            let factor = 1. / sum;
            for v in &mut f[u(i, beg)..=u(i, end) + 2] {
                *v *= factor;
            }
        }
        let (beg, end) = bounds(l_query);
        let mut sum = 0.;
        for k in beg..=end {
            let p = u(l_query, k);
            sum += f[p] * sM + f[p + 1] * sI;
        }
        s[l_query + 1] = sum;
        // Backward pass.
        for k in beg..=end {
            let p = u(l_query, k);
            b[p] = sM / s[l_query] / s[l_query + 1];
            b[p + 1] = sI / s[l_query] / s[l_query + 1];
        }
        for i in (1..l_query).rev() {
            let (beg, end) = bounds(i);
            let y = if i > 1 { 1. } else { 0. };
            for k in (beg..=end).rev() {
                let p = u(i, k);
                let v11 = u(i + 1, k + 1);
                let v10 = u(i + 1, k);
                let v01 = u(i, k + 1);
                let e = if k >= l_ref {
                    0.
                } else {
                    calcEpsilon(reference[k], query[qstart + i], quals[qstart + i])
                } * b[v11];
                b[p] = e * m[0] + EI * m[1] * b[v10 + 1] + m[2] * b[v01 + 2];
                b[p + 1] = e * m[3] + EI * m[4] * b[v10 + 1];
                b[p + 2] = (e * m[6] + m[8] * b[v01 + 2]) * y;
            }
            let factor = 1. / s[i];
            for v in &mut b[u(i, beg)..=u(i, end) + 2] {
                *v *= factor;
            }
        }
        // b[0] in BAQ.java is a diagnostic checksum without a consumer.
        // MAP chooses the first maximum, visiting M before I at each k.
        for i in 1..=l_query {
            let (beg, end) = bounds(i);
            let mut sum = 0.;
            let mut max = 0.;
            let mut max_k = -1;
            for k in beg..=end {
                let p = u(i, k);
                for event in 0..2 {
                    let z = f[p + event] * b[p + event];
                    sum += z;
                    if z > max {
                        max = z;
                        max_k = (((k - 1) << 2) | event) as i32;
                    }
                }
            }
            max /= sum;
            self.state[qstart + i - 1] = max_k;
            let quality = (-4.343 * natural_log(1. - max) + 0.499) as i32;
            self.bq[qstart + i - 1] = if quality > 100 {
                99
            } else {
                quality.max(i32::from(MIN_BASE_QUAL)) as u8
            };
        }
        Ok(())
    }
    fn getReferenceWindowForRead(read: &SAMRecord, bandWidth: usize) -> HtsResult<(i32, i32)> {
        let cigar = read.getCigar().map_err(sam_error)?.getCigarElements();
        let first = cigar
            .first()
            .filter(|e| e.getOperator() == CigarOperator::I)
            .map_or(0, |e| e.getLength());
        let last = cigar
            .last()
            .filter(|e| e.getOperator() == CigarOperator::I)
            .map_or(0, |e| e.getLength());
        let offset = (bandWidth / 2) as i32;
        let start = read
            .getAlignmentStart()
            .wrapping_sub(offset)
            .wrapping_sub(first)
            .max(1);
        let stop = read
            .getAlignmentEnd()
            .map_err(sam_error)?
            .wrapping_add(offset)
            .wrapping_add(last);
        if stop < start {
            return Err(invalid("Invalid reference window for BAQ"));
        }
        Ok((start, stop))
    }
    fn calculateQueryRange(read: &SAMRecord) -> HtsResult<Option<(usize, usize)>> {
        let mut queryStart = None;
        let mut queryStop = 0;
        let mut readI = 0;
        for elt in read.getCigar().map_err(sam_error)?.getCigarElements() {
            match elt.getOperator().enumToCharacter() {
                b'N' => return Ok(None),
                b'H' | b'P' | b'D' => (),
                b'I' | b'S' | b'M' | b'=' | b'X' => {
                    let prev = readI;
                    readI += elt.getLength() as usize;
                    if elt.getOperator() != CigarOperator::S {
                        queryStart.get_or_insert(prev);
                        queryStop = readI;
                    }
                }
                _ => return Err(invalid("BUG: Unexpected CIGAR element")),
            }
        }
        Ok(queryStart
            .filter(|&s| s < queryStop)
            .map(|s| (s, queryStop)))
    }
    fn calcBAQFromHMM(
        &mut self,
        read: &SAMRecord,
        refDS: &mut ReferenceContext,
    ) -> HtsResult<bool> {
        let (left, right) = Self::getReferenceWindowForRead(read, DEFAULT_BANDWIDTH)?;
        let contig = read.getReferenceName();
        let length = refDS
            .getSequenceDictionary()?
            .getSequence(contig)
            .ok_or("Unknown reference sequence")?
            .getSequenceLength();
        if right > length {
            return Ok(false);
        }
        let reference = refDS.getWindowBases(contig, left, right)?;
        let refOffset = left - read.getAlignmentStart();
        let Some((queryStart, queryEnd)) = Self::calculateQueryRange(read)? else {
            return Ok(false);
        };
        let bases = read.getReadBases().unwrap_or_default();
        let quals = read.getBaseQualities().unwrap_or_default();
        self.hmm_glocal(
            reference.as_ref(),
            bases,
            queryStart,
            queryEnd - queryStart,
            quals,
        )?;
        let mut readI = 0;
        let mut refI = 0;
        for elt in read.getCigar().map_err(sam_error)?.getCigarElements() {
            let l = elt.getLength() as usize;
            if elt.getOperator().consumesReadBases() && readI + l > quals.len() {
                return Err(invalid("CIGAR exceeds BAQ read length"));
            }
            match elt.getOperator().enumToCharacter() {
                b'N' => return Ok(false),
                b'H' | b'P' => (),
                b'S' | b'I' => {
                    if elt.getOperator() == CigarOperator::S {
                        refI += l;
                    }
                    self.bq[readI..readI + l].copy_from_slice(&quals[readI..readI + l]);
                    readI += l;
                }
                b'D' => refI += l,
                b'M' | b'=' | b'X' => {
                    for i in readI..readI + l {
                        let expectedPos = refI as i32 - refOffset + (i - readI) as i32;
                        self.bq[i] = capBaseByBAQ(quals[i], self.bq[i], self.state[i], expectedPos);
                    }
                    readI += l;
                    refI += l;
                }
                _ => return Err(invalid("BUG: Unexpected CIGAR element")),
            }
        }
        if readI != quals.len() {
            self.bq.copy_from_slice(quals);
        }
        Ok(true)
    }
    fn encodeBQTag(&mut self, read: &SAMRecord) -> HtsResult<()> {
        self.tag.clear();
        for (&raw, &baq) in read
            .getBaseQualities()
            .unwrap_or_default()
            .iter()
            .zip(&self.bq)
        {
            let tag = i32::from(raw as i8) + 64 - i32::from(baq as i8);
            if tag < 0 {
                return Err(invalid(
                    "BAQ tag calculation error. BAQ value above base quality",
                ));
            }
            if tag > 127 {
                return Err(exception("org.broadinstitute.hellbender.exceptions.UserException$MisencodedQualityScoresRead",
                    format!("we encountered an extremely high quality score ({raw}) with BAQ correction factor of {baq}")));
            }
            self.tag.push(tag as u8);
        }
        Ok(())
    }
    fn excludeReadFromBAQ(read: &SAMRecord) -> bool {
        !crate::read_walker_native::mapped(read)
            || read.getReadFailsVendorQualityCheckFlag()
            || read.getDuplicateReadFlag()
    }
    // BaseRecalibrationEngine consumes the tag immediately and never emits
    // the transformed read. Keep the tag bytes directly in this workspace.
    pub(crate) fn baqRead(
        &mut self,
        read: &SAMRecord,
        refDS: &mut ReferenceContext,
    ) -> HtsResult<Option<&[u8]>> {
        if Self::excludeReadFromBAQ(read) {
            let Some(previous) = read
                .getStringAttribute(BAQ_TAG)
                .map_err(crate::variant_walker::native::user)?
            else {
                return Ok(None);
            };
            self.tag.clear();
            self.tag.extend_from_slice(previous.as_bytes());
        } else {
            if !self.calcBAQFromHMM(read, refDS)? {
                return Ok(None);
            }
            self.encodeBQTag(read)?;
        }
        Ok(Some(&self.tag))
    }
}
