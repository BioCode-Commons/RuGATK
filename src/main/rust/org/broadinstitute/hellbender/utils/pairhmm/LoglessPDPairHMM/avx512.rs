//! AVX512 arithmetic for complete GKL PD batches. Each lane holds a
//! different read row on the same diagonal of one read/haplotype pair.
//! No likelihood is reduced across lanes or across pairs.
use super::{canonical, Read, DELETION, INITIAL_CONDITION, PD, TRISTATE_CORRECTION};
use crate::pairhmm_model_native::Transitions;
use std::arch::x86_64::{
    __m512d, _mm512_add_pd as add, _mm512_alignr_epi64 as align, _mm512_castpd_si512 as integer,
    _mm512_castsi512_pd as floating, _mm512_cvtsd_f64 as first, _mm512_fmadd_pd as fma,
    _mm512_mask_blend_pd as blend, _mm512_mask_max_pd as masked_max, _mm512_maskz_mov_pd as keep,
    _mm512_mul_pd as mul, _mm512_permutexvar_pd as permute, _mm512_set1_epi64 as splat_int,
    _mm512_set1_pd as splat, _mm512_setr_epi64 as load_int, _mm512_setr_pd as load,
    _mm512_setzero_pd as zero, _mm512_setzero_si512 as zero_int, _mm512_test_epi64_mask as test,
};
const LANES: usize = 8;
#[derive(Default)]
pub(super) struct Scratch {
    row: Vec<[__m512d; 3]>,
}

impl Scratch {
    #[target_feature(enable = "avx512f")]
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
                values.map(|v| load(v[0], v[1], v[2], v[3], v[4], v[5], v[6], v[7]));
            let mask = load_int(
                bases[0], bases[1], bases[2], bases[3], bases[4], bases[5], bases[6], bases[7],
            );
            let final_lane = splat_int((active - 1) as i64);
            let mut hap = zero_int();
            let mut sum = 0.0;
            let mut left = [z; 3];
            let mut diag = [z; 3];
            if index == 0 {
                diag[2] = keep(1, init);
            }
            let mut branch = [z; 3];
            let mut inside = 0u8;
            for j in 1..h.len() + active {
                // j is the column for lane zero. The last live lane
                // reaches column j-active+1. Padding stays outside the sum.
                let top = if index == 0 {
                    [z, z, init]
                } else {
                    self.row[j]
                };
                let above: [__m512d; 3] = std::array::from_fn(|i| {
                    floating(align::<7>(integer(left[i]), integer(top[i])))
                });
                let code = h.get(j - 1).copied().unwrap_or(0);
                hap = align::<7>(hap, splat_int(i64::from(code)));
                let prior = blend(test(mask, hap), non, yes);
                // Only the AVX512 order contracts these four operations.
                let indels = fma(diag[2], to_match, mul(diag[1], to_match));
                let m = mul(prior, fma(diag[0], mm, indels));
                let x = fma(above[1], gap, mul(above[0], ins));
                let y = fma(left[2], gap, mul(left[0], del));
                if last && j >= active {
                    sum += first(permute(final_lane, add(m, x)));
                }
                // Every row has its own deletion state. A lone DEL_END
                // branches at this column and immediately rejoins. Only
                // the unmerged values contribute to the terminal sum.
                let mut next = [m, x, y];
                let marked = test(events, hap);
                if marked != 0 {
                    let begin = marked & !inside;
                    let end = test(ends, hap);
                    for i in 0..3 {
                        branch[i] = blend(begin, branch[i], left[i]);
                        next[i] = masked_max(next[i], end, branch[i], next[i]);
                    }
                    inside = (inside | marked) & !end;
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
