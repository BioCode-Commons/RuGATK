//! AVX2 arithmetic for complete GKL PD batches. Each lane holds a
//! different read row on the same diagonal of one read/haplotype pair.
//! No likelihood is reduced across lanes or across pairs.
use super::{canonical, Read, DELETION, INITIAL_CONDITION, PD, TRISTATE_CORRECTION};
use crate::pairhmm_model_native::Transitions;
use std::arch::x86_64::{
    __m256d, _mm256_add_pd as add, _mm256_and_si256 as and, _mm256_andnot_si256 as andnot,
    _mm256_blend_epi32 as merge_int, _mm256_blend_pd as merge, _mm256_blendv_pd as blend,
    _mm256_castsi256_pd as floating, _mm256_cmpgt_epi64 as positive, _mm256_cvtsd_f64 as first,
    _mm256_max_pd as max, _mm256_mul_pd as mul, _mm256_or_si256 as or,
    _mm256_permute4x64_epi64 as rotate_int, _mm256_permute4x64_pd as rotate,
    _mm256_set1_epi64x as splat_int, _mm256_set1_pd as splat, _mm256_setr_epi64x as load_int,
    _mm256_setr_pd as load, _mm256_setzero_pd as zero, _mm256_setzero_si256 as zero_int,
    _mm256_testz_si256 as test_zero,
};
const LANES: usize = 4;
#[derive(Default)]
pub(super) struct Scratch {
    row: Vec<[__m256d; 3]>,
}

impl Scratch {
    #[target_feature(enable = "avx2")]
    pub(super) fn compute(
        &mut self,
        h: &[u8],
        read: Read<'_>,
        transitions: &[Transitions],
        errors: &[f64; 255],
    ) -> Option<f64> {
        // Non-canonical bases use the full case-sensitive matching logic.
        // Unsuitable inputs can always rerun the independent rolling rows.
        if read.bases.is_empty() || read.bases.iter().any(|&x| canonical(x) == 0) {
            return None;
        }
        let z = zero();
        let init = splat(INITIAL_CONDITION / h.len() as f64);
        let events = splat_int(i64::from(DELETION));
        let ends = splat_int(i64::from(PD::DEL_END));
        self.row.resize(h.len() + LANES, [z; 3]);
        for (index, chunk) in transitions.chunks(LANES).enumerate() {
            let active = chunk.len();
            let last = (index * LANES + active) == transitions.len();
            let mut values = [[0.0; LANES]; 7];
            let mut bases = [0i64; LANES];
            for (j, t) in chunk.iter().enumerate() {
                let offset = index * LANES + j;
                let q = errors[read.quals[offset] as usize];
                values[0][j] = t.matchToMatch;
                values[1][j] = t.indelToMatch;
                values[2][j] = t.matchToInsertion;
                values[3][j] = t.matchToDeletion;
                values[4][j] = t.insertionToInsertion;
                values[5][j] = q / TRISTATE_CORRECTION;
                values[6][j] = 1.0 - q;
                bases[j] = i64::from(canonical(read.bases[offset]));
            }
            let [mm, to_match, ins, del, gap, non, yes] =
                values.map(|v| load(v[0], v[1], v[2], v[3]));
            let mask = load_int(bases[0], bases[1], bases[2], bases[3]);
            let mut hap = zero_int();
            let mut sum = 0.0;
            let mut left = [z; 3];
            let mut diag = [z; 3];
            if index == 0 {
                diag[2] = merge::<1>(z, init);
            }
            let mut branch = [z; 3];
            let mut inside = zero_int();
            for j in 1..h.len() + active {
                // j is the column for lane zero. The last live lane
                // reaches column j-active+1. Padding stays outside the sum.
                let top = if index == 0 {
                    [z, z, init]
                } else {
                    self.row[j]
                };
                let above: [__m256d; 3] =
                    std::array::from_fn(|i| rotate::<0x93>(merge::<8>(left[i], top[i])));
                let code = h.get(j - 1).copied().unwrap_or(0);
                hap = rotate_int::<0x93>(merge_int::<0xc0>(hap, splat_int(i64::from(code))));
                let prior = blend(non, yes, floating(positive(and(mask, hap), zero_int())));
                // The GKL AVX2 order rounds each individual product.
                let indels = add(mul(diag[1], to_match), mul(diag[2], to_match));
                let m = mul(prior, add(mul(diag[0], mm), indels));
                let x = add(mul(above[0], ins), mul(above[1], gap));
                let y = add(mul(left[0], del), mul(left[2], gap));
                if last && j >= active {
                    let v = add(m, x);
                    sum += first(match active {
                        1 => v,
                        2 => rotate::<1>(v),
                        3 => rotate::<2>(v),
                        _ => rotate::<3>(v),
                    });
                }
                // Every row has its own deletion state. A lone DEL_END
                // branches at this column and immediately rejoins. Only
                // the unmerged values contribute to the terminal sum.
                let mut next = [m, x, y];
                if test_zero(events, hap) == 0 {
                    let marked = positive(and(events, hap), zero_int());
                    let begin = floating(andnot(inside, marked));
                    let end = positive(and(ends, hap), zero_int());
                    for i in 0..3 {
                        branch[i] = blend(branch[i], left[i], begin);
                        next[i] = blend(next[i], max(branch[i], next[i]), floating(end));
                    }
                    inside = andnot(end, or(inside, marked));
                }
                left = next;
                diag = above;
                if !last && j >= LANES {
                    self.row[j + 1 - LANES] = left;
                }
            }
            if last {
                return sum.is_finite().then_some(sum);
            }
        }
        None
    }
}
