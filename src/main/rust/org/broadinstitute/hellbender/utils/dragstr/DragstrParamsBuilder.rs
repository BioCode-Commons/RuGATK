//! One independent row per period, combined in period order after estimation.
#![allow(non_snake_case)]
use crate::{
    double_sequence::DoubleSequence,
    dragstr_params::DragstrParams,
    failure::{Failure, HtsResult},
};
use rupicard_core::picard::fingerprint::haplotype_probabilities_using_log_likelihoods::probability_pow10;
pub(crate) struct DragstrParamsBuilder {
    pub(crate) gp: Vec<f64>,
    pub(crate) gcp: Vec<f64>,
    pub(crate) api: Vec<f64>,
}
impl DragstrParamsBuilder {
    pub(crate) fn new(repeats: usize) -> Self {
        Self {
            gp: vec![0.; repeats],
            gcp: vec![0.; repeats],
            api: vec![0.; repeats],
        }
    }
    pub(crate) fn set(&mut self, range: (usize, usize), gp: f64, gcp: f64, api: f64) {
        for i in range.0 - 1..range.1 {
            self.gp[i] = gp;
            self.gcp[i] = gcp;
            self.api[i] = api;
        }
    }
    pub(crate) fn make(rows: Vec<Self>, gopValues: &DoubleSequence) -> HtsResult<DragstrParams> {
        let periods = rows.len();
        let repeats = rows[0].gp.len();
        let mut gop = Vec::with_capacity(periods);
        let mut gcp = Vec::with_capacity(periods);
        let mut api = Vec::with_capacity(periods);
        let (min, max, step) = (gopValues.min(), gopValues.max(), gopValues.step());
        if step <= 0.0
            || max > 50.0
            || min < 0.0
            || (step.is_finite() && (step * 4.0).fract() != 0.0)
        {
            return Err(Failure(
                69,
                "DRAGstr GOP search requires a positive multiple of 0.25 in the range 0..50."
                    .into(),
            ));
        }
        for (i, row) in rows.into_iter().enumerate() {
            let mut result = Vec::with_capacity(repeats);
            for j in 0..repeats {
                // The upstream search starts at zero, applying the lower bound only afterwards.
                let value = Self::gopCalculation(row.gp[j], row.gcp[j], i + 1, 0.0, max, step)?;
                result.push(min.max(value));
            }
            gop.push(result);
            gcp.push(row.gcp);
            api.push(row.api);
        }
        DragstrParams::of(
            periods as i32,
            repeats as i32,
            gop,
            gcp,
            api,
            "<non-persistent>".into(),
        )
    }
    fn gopCalculation(
        gp: f64,
        gcp: f64,
        period: usize,
        minGop: f64,
        maxGop: f64,
        stepwise: f64,
    ) -> HtsResult<f64> {
        let gpProb = probability_pow10(-0.1 * gp);
        let mut bestGop = minGop;
        let c = probability_pow10(-0.1 * gcp);
        let mut bestCost = f64::INFINITY;
        let mut gop = minGop;
        let previous = c.powf((period - 1) as f64);
        while maxGop - gop > -0.001 {
            let g = probability_pow10(-0.1 * gop);
            let prGap = g * previous * (1.0 - c);
            let prNoGap = prNoGap(1.0 - 2.0 * g, period, (gop * 4.0) as usize)?;
            let cost = (prGap / prNoGap - gpProb).abs();
            if cost < bestCost {
                bestGop = gop;
                bestCost = cost;
            }
            gop += stepwise;
        }
        Ok(bestGop)
    }
}
// Reproduce Math.pow(1-2*g,period+1) on the complete default GOP grid,
// including the part below its final floor. Java binary64 pow can differ
// by an ulp from a correctly rounded product. The division and subtraction
// in gopCalculation can magnify that difference.
//
// Regeneration for Temurin 17.0.21.1+2, Linux x86-64. For p=1..10 and
// q=0..200 let x = 1.0-2.0*Math.pow(10.0,-0.1*(q/4.0)), y = Math.pow(x,p+1).
// Pack (Double.doubleToRawLongBits(y) & 3L) << (2*(q%32)) into word q/32
// of row p-1. The SHA-256 of all (x,y) pairs, big-endian, p outermost, is
// 0591fb07d0259cb4ccd6fe940c4bdda46942b3e2400ca672cda1cea08f82e066.
#[rustfmt::skip]
const POW_LOW_BITS:[[u64;7];10]=[
    [0xa3cfdcdde66aaf3c,0xd0e5ce14ec347973,0x4d0dfa78b02b3c71,0xd6172c488f7f90bf,0xf55c90db600bf8c2,0xea1ed76134e2f596,0x000000000002946d,],
    [0x6091da8424255e48,0x2aa66d9dbb29b8e5,0x3f48838b5ff7b5dc,0x3e31f4fea8a0e30d,0xb9e95ea50f99668d,0x5bda879aa3306261,0x000000000002d537,],
    [0xb5fa6ca065a79cc0,0x33f9dc0f826a1349,0xc278380b3638e6e2,0xdc791d6f2929ae40,0x2db4ad59440d5cbe,0x3d9448a5adacea61,0x000000000002e640,],
    [0x4732b340419a2654,0xe88c67fb6f9a11d1,0x58938ec3f42f990c,0xeb9f082003f0b0fc,0xf3ecd7fc793c3484,0xcd0ff9492eb0f4de,0x000000000001eb2a,],
    [0x12b09b7e30df4588,0x349d2e524c5b9a91,0x1bc0b602446638ca,0xc5f7a99d07f35093,0xee87ddc24af47269,0x61bcda1cad6955bd,0x00000000000095a4,],
    [0x8bd7a49b7e1b7c0c,0xa785b25c5d5b726b,0x8666f59275e60102,0xf588ac0a9c870bef,0x6a8394e8e6f35467,0x47115cf12ed27033,0x000000000003bc41,],
    [0x706bafee0df4d36c,0x22cb28d1c6e94404,0xb98c94201091e91d,0xab2b6fbdeaa8e54e,0xe820cd04d4d43478,0x9125ea9bbdf44069,0x000000000001fb6a,],
    [0x114a00b4412e2248,0x2a454f4ce21792cd,0x4e7700dbcdc8fe35,0x67b7e851f401bb21,0x6e8f7a446765b66c,0x031e34c36effb148,0x000000000002401b,],
    [0xa89f98a16fff91b8,0x25a3d70076ffbd5f,0x6a708dc10b33eeb4,0x387511be54cd7344,0x69bb5fbf7cc0c365,0x42e6c78c4eb6706d,0x0000000000023adb,],
    [0x70b4f11c2e7d2444,0xa399d72f6f0d7e76,0xb5a90ad1d56a5302,0x71a43555bd838ca5,0x1654fff559d4098c,0x3454179212b21268,0x0000000000027a05,],
];
fn prNoGap(x: f64, period: usize, q: usize) -> HtsResult<f64> {
    // Retain the residual of every multiplication. For exponent 2..11
    // the nearest value and its two neighbours suffice on this grid.
    let (mut high, mut low) = (x, 0.0);
    for _ in 0..period {
        let product = high * x;
        low = high.mul_add(x, -product) + low * x;
        high = product;
    }
    let bits = (high + low).to_bits();
    let residue = POW_LOW_BITS[period - 1][q / 32] >> (2 * (q % 32));
    match residue.wrapping_sub(bits) & 3 {
        0 => Ok(f64::from_bits(bits)),
        1 => Ok(f64::from_bits(bits + 1)),
        3 => Ok(f64::from_bits(bits - 1)),
        _ => Err(Failure(
            69,
            "GOP arithmetic is outside the verified JDK rounding range.".into(),
        )),
    }
}
