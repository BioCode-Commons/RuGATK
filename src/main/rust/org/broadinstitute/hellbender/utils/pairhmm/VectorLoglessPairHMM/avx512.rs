//! AVX512 stripes for Linux/x86_64 GKL 0.9.1. Each lane computes one
//! read row. A diagonal shift advances all three states to the next row.
//! The scalar kernel owns the probabilities and final precision selection.
//! Interleaving two independent suffixes hides arithmetic latency without
//! regrouping terms. Equal-length prefixes share only bit-identical states.

pub(super) mod single {
    pub(crate) use std::arch::x86_64::{
        __m512 as Register, _mm512_add_ps as add, _mm512_alignr_epi32 as align,
        _mm512_castps_si512 as integer, _mm512_castsi512_ps as floating,
        _mm512_cmp_ps_mask as compare, _mm512_cvtss_f32 as first_lane, _mm512_fmadd_ps as fma,
        _mm512_mask_blend_ps as blend, _mm512_maskz_mov_ps as keep, _mm512_mul_ps as mul,
        _mm512_permutexvar_ps as permute, _mm512_set1_epi32 as splat_int, _mm512_set1_ps as splat,
        _mm512_setr_epi32 as load_int, _mm512_setr_ps as load, _mm512_setzero_ps as zero,
        _mm512_test_epi32_mask as test,
    };
    pub(crate) type Int = i32;
    pub(crate) const LANES: usize = 16;
}
pub(super) mod double {
    pub(crate) use std::arch::x86_64::{
        __m512d as Register, _mm512_add_pd as add, _mm512_alignr_epi64 as align,
        _mm512_castpd_si512 as integer, _mm512_castsi512_pd as floating,
        _mm512_cmp_pd_mask as compare, _mm512_cvtsd_f64 as first_lane, _mm512_fmadd_pd as fma,
        _mm512_mask_blend_pd as blend, _mm512_maskz_mov_pd as keep, _mm512_mul_pd as mul,
        _mm512_permutexvar_pd as permute, _mm512_set1_epi64 as splat_int, _mm512_set1_pd as splat,
        _mm512_setr_epi64 as load_int, _mm512_setr_pd as load, _mm512_setzero_pd as zero,
        _mm512_test_epi64_mask as test,
    };
    pub(crate) type Int = i64;
    pub(crate) const LANES: usize = 8;
}

macro_rules! pack {
    (single, $f:ident, $x:ident) => {
        $f(
            $x[0], $x[1], $x[2], $x[3], $x[4], $x[5], $x[6], $x[7], $x[8], $x[9], $x[10], $x[11],
            $x[12], $x[13], $x[14], $x[15],
        )
    };
    (double,$f:ident,$x:ident) => {
        $f($x[0], $x[1], $x[2], $x[3], $x[4], $x[5], $x[6], $x[7])
    };
}
macro_rules! stripes {
    ($name:ident) => {
        // These lanes depend only on the current read, not on either
        // haplotype. Refresh them once per read and precision. Only the
        // final stripe needs padding, as in the original diagonal loop.
        #[target_feature(enable = "avx512f")]
        fn prepareAVX512(&mut self, mut priors: impl ExactSizeIterator<Item = Prior>) {
            use super::avx512::$name::*;
            self.readLength = priors.len();
            let count = self.readLength.div_ceil(LANES);
            self.packed.clear();
            self.packed.reserve(count);
            for _ in 0..count {
                let mut values = [[0.0 as T; LANES]; 7];
                let mut bases = [0 as Int; LANES];
                for (j, t) in priors.by_ref().take(LANES).enumerate() {
                    values[0][j] = t.mm;
                    values[1][j] = t.gapToMatch;
                    values[2][j] = t.ins;
                    values[3][j] = t.del;
                    values[4][j] = t.gap;
                    values[5][j] = t.values[0];
                    values[6][j] = t.values[1];
                    bases[j] = Int::from(t.base);
                }
                self.packed.push((
                    values.map(|v| pack!($name, load, v)),
                    pack!($name, load_int, bases),
                ));
            }
        }

        #[target_feature(enable = "avx512f")]
        pub(super) fn computeAVX512<const W: usize>(
            &mut self,
            h: [&[u8]; W],
            shared: usize,
        ) -> [T; W] {
            use super::avx512::$name::*;
            use std::arch::x86_64::{
                _mm_setzero_si128, _mm512_broadcast_i32x4, _mm512_extracti32x4_epi32,
                _mm512_setzero_si512, _CMP_NLT_UQ,
            };
            const SHIFT: i32 = (LANES - 1) as i32;
            let minimum = splat(T::MIN_POSITIVE);
            macro_rules! flush {
                ($v:expr) => {{
                    let v = $v;
                    keep(compare::<_CMP_NLT_UQ>(v, minimum), v)
                }};
            }
            let z = zero();
            // W is two for adjacent haplotypes, one for the remainder or a
            // double-precision retry. The shorter suffix stops independently.
            let max = h.iter().map(|s| s.len()).max().unwrap();
            let init = h.map(|row| splat(INITIAL_CONSTANT / row.len() as T));
            let n = self.readLength;
            if n > LANES && self.stripe.len() < (max + LANES) * W {
                self.stripe.resize((max + LANES) * W, [_mm_setzero_si128(); 3]);
            }
            for (index, &([mm, toMatch, ins, del, gap, non, yes], read)) in
                self.packed.iter().enumerate()
            {
                let active = LANES.min(n - index * LANES);
                let last = index * LANES + active == n;
                let mut hap = [_mm512_setzero_si512(); W];
                let (mut sumM, mut sumX) = ([z; W], [z; W]);
                let mut left = [[z; 3]; W];
                let mut diag = [[z; 3]; W];
                if index == 0 {
                    for k in 0..W {
                        diag[k][2] = keep(1, init[k]);
                    }
                }
                // j is the column of lane zero. The last lane reaches
                // column j + 1 - LANES. Hence every top dependency needed
                // after the fork was already written by the split loop of
                // the preceding stripe. The shared loop needs just slot 0.
                macro_rules! advance {
                    ($column:expr,$stream:expr) => {{
                        let j = $column;
                        let k = $stream;
                        // alignr with SHIFT = LANES - 1 consumes only the
                        // highest lane of the preceding stripe. Broadcasting
                        // its last 128 bits therefore restores every bit used
                        // by both the f32 and f64 recurrences.
                        let top = if index == 0 {
                            [integer(z), integer(z), integer(init[k])]
                        } else {
                            self.stripe[W * j + k].map(|v| _mm512_broadcast_i32x4(v))
                        };
                        let above: [Register; 3] = std::array::from_fn(|i| {
                            floating(align::<SHIFT>(integer(left[k][i]), top[i]))
                        });
                        let code = h[k].get(j - 1).copied().unwrap_or(0);
                        hap[k] = align::<SHIFT>(hap[k], splat_int(Int::from(code)));
                        let prior = blend(test(read, hap[k]), non, yes);
                        // A subnormal returned by the final FMA remains
                        // below MIN_POSITIVE after multiplying by a prior
                        // in [0,1]. Flush once after that product. Every
                        // product preceding an addition is flushed first.
                        let p = flush!(fma(diag[k][1], toMatch, flush!(mul(diag[k][0], mm))));
                        let p = fma(diag[k][2], toMatch, p);
                        let m = flush!(mul(p, prior));
                        let x = flush!(fma(above[1], gap, flush!(mul(above[0], ins))));
                        let y = flush!(fma(left[k][2], gap, flush!(mul(left[k][0], del))));
                        left[k] = [m, x, y];
                        diag[k] = above;
                        if last {
                            sumM[k] = add(sumM[k], m);
                            sumX[k] = add(sumX[k], x);
                        } else if j >= LANES {
                            self.stripe[W * (j + 1 - LANES) + k] =
                                left[k].map(|v| _mm512_extracti32x4_epi32::<3>(integer(v)));
                        }
                    }};
                }
                for j in 1..=shared {
                    advance!(j, 0);
                }
                if shared != 0 {
                    for k in 1..W {
                        left[k] = left[0];
                        diag[k] = diag[0];
                        hap[k] = hap[0];
                        sumM[k] = sumM[0];
                        sumX[k] = sumX[0];
                    }
                }
                for j in shared + 1..max + active {
                    for k in 0..W {
                        // A shorter input must stop at its own last live
                        // diagonal, including the partial final stripe.
                        if j < h[k].len() + active {
                            advance!(j, k);
                        }
                    }
                }
                if last {
                    return std::array::from_fn(|k| {
                        first_lane(permute(
                            splat_int((active - 1) as Int),
                            add(sumM[k], sumX[k]),
                        ))
                    });
                }
            }
            [0.0; W]
        }
    };
}
