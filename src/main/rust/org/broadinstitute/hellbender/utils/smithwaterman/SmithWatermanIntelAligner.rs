//! Eight consecutive Smith-Waterman rows. Lane k on step d
//! computes (row + k, d - k), with one-based columns. Carry the last
//! live lane's score and vertical gap across strips.
use super::{calculate_cigar, Alignment, Gap, OverhangStrategy, Parameters};
use std::arch::x86_64::*;
const N: usize = 8;

#[derive(Default)]
pub(super) struct Scratch {
    edges: Vec<(i32, Gap)>,
    trace: Vec<[i32; N]>,
    reversed: Vec<i32>,
}

#[target_feature(enable = "avx2")]
fn load([a, b, c, d, e, f, g, h]: [i32; N]) -> __m256i {
    _mm256_setr_epi32(a, b, c, d, e, f, g, h)
}
#[target_feature(enable = "avx2")]
fn store(x: __m256i) -> [i32; N] {
    [
        _mm256_extract_epi32::<0>(x),
        _mm256_extract_epi32::<1>(x),
        _mm256_extract_epi32::<2>(x),
        _mm256_extract_epi32::<3>(x),
        _mm256_extract_epi32::<4>(x),
        _mm256_extract_epi32::<5>(x),
        _mm256_extract_epi32::<6>(x),
        _mm256_extract_epi32::<7>(x),
    ]
}

impl Scratch {
    #[target_feature(enable = "avx2")]
    pub(super) fn align(
        &mut self,
        reference: &[u8],
        alternate: &[u8],
        p: Parameters,
        strategy: OverhangStrategy,
    ) -> Result<Alignment, &'static str> {
        let width = alternate.len();
        let height = reference.len();
        let penalize = matches!(
            strategy,
            OverhangStrategy::Indel | OverhangStrategy::LeadingIndel
        );
        // Scores on row zero and column zero in the scalar recurrence.
        let boundary = |n: usize| {
            if n == 0 {
                0
            } else {
                p.gap_open_penalty
                    .wrapping_add(p.gap_extend_penalty.wrapping_mul((n - 1) as i32))
            }
        };
        let stride = width + N - 1;
        let bad = |_| "alignment matrix is too large";
        let size = height
            .div_ceil(N)
            .checked_mul(stride)
            .ok_or("alignment matrix dimension overflow")?;
        self.trace.clear();
        self.trace.try_reserve(size).map_err(bad)?;
        self.edges.clear();
        self.edges.try_reserve(stride + 1).map_err(bad)?;
        self.edges.resize(stride + 1, (0, Gap::INITIAL));
        if penalize {
            for c in 1..=width {
                self.edges[c].0 = boundary(c);
            }
        }
        self.reversed.clear();
        self.reversed.try_reserve(width + 2 * N).map_err(bad)?;
        self.reversed.resize(N, 0);
        self.reversed
            .extend(alternate.iter().rev().map(|&b| i32::from(b)));
        self.reversed.resize(width + 2 * N, 0);
        let zero = _mm256_setzero_si256();
        let initial = _mm256_set1_epi32(Gap::INITIAL.score);
        let lanes = load([0, 1, 2, 3, 4, 5, 6, 7]);
        let permutation = load([0, 0, 1, 2, 3, 4, 5, 6]);
        let one = _mm256_set1_epi32(1);
        let open = _mm256_set1_epi32(p.gap_open_penalty);
        let extend = _mm256_set1_epi32(p.gap_extend_penalty);
        let advance = |prior, edge| {
            _mm256_blend_epi32::<1>(
                _mm256_permutevar8x32_epi32(prior, permutation),
                _mm256_set1_epi32(edge),
            )
        };
        let transition = |previous, gap, count| {
            let opening = _mm256_add_epi32(previous, open);
            let extending = _mm256_add_epi32(gap, extend);
            let reset = _mm256_cmpgt_epi32(opening, extending);
            (
                _mm256_max_epi32(opening, extending),
                _mm256_add_epi32(_mm256_andnot_si256(reset, count), one),
            )
        };
        let mut best = i32::MIN;
        let mut end_i = 0usize;
        let mut end_j = width;
        for (strip, bases) in reference.chunks(N).enumerate() {
            let active = bases.len();
            let mut ref_bases = [0i32; N];
            for (r, &b) in ref_bases.iter_mut().zip(bases) {
                *r = i32::from(b);
            }
            let target = load(ref_bases);
            // Lane k starts at d = k + 1. Until then it must hold the
            // left boundary so the next lane sees the correct diagonal.
            let left = if penalize {
                load(std::array::from_fn(|k| boundary(strip * N + k + 1)))
            } else {
                zero
            };
            let mut current = left;
            let mut diagonal = if penalize {
                _mm256_set1_epi32(boundary(strip * N))
            } else {
                zero
            };
            let mut h = initial;
            let mut v = initial;
            let mut hlen = zero;
            let mut vlen = zero;
            for d in 1..width + active {
                let rev = width + N - d;
                let query = load(self.reversed[rev..rev + N].try_into().unwrap());
                let (top, gap) = self.edges[d];
                let north = advance(current, top);
                let substitution = _mm256_blendv_epi8(
                    _mm256_set1_epi32(p.mismatch_penalty),
                    _mm256_set1_epi32(p.match_value),
                    _mm256_cmpeq_epi32(target, query),
                );
                let match_score = _mm256_add_epi32(diagonal, substitution);
                (v, vlen) = transition(north, advance(v, gap.score), advance(vlen, gap.len));
                (h, hlen) = transition(current, h, hlen);
                let gap_score = _mm256_max_epi32(v, h);
                let gap_step = _mm256_blendv_epi8(
                    _mm256_sub_epi32(zero, hlen),
                    vlen,
                    _mm256_cmpgt_epi32(v, h),
                );
                let step = _mm256_and_si256(_mm256_cmpgt_epi32(gap_score, match_score), gap_step);
                self.trace.push(store(step));
                current = _mm256_max_epi32(
                    _mm256_max_epi32(gap_score, match_score),
                    _mm256_set1_epi32(-100_000_000),
                );
                diagonal = north;
                if d < N {
                    // Boundary cells carry no open gap.
                    let valid = _mm256_cmpgt_epi32(_mm256_set1_epi32(d as i32), lanes);
                    current = _mm256_blendv_epi8(left, current, valid);
                    h = _mm256_blendv_epi8(initial, h, valid);
                    hlen = _mm256_and_si256(valid, hlen);
                    v = _mm256_blendv_epi8(initial, v, valid);
                    vlen = _mm256_and_si256(valid, vlen);
                }
                if d >= active {
                    let bottom = active - 1;
                    self.edges[d - bottom] = (
                        store(current)[bottom],
                        Gap {
                            score: store(v)[bottom],
                            len: store(vlen)[bottom],
                        },
                    );
                }
                if d >= width {
                    let k = d - width;
                    let score = store(current)[k];
                    if score >= best {
                        best = score;
                        end_i = strip * N + k + 1;
                    }
                }
            }
        }
        if strategy == OverhangStrategy::Indel {
            end_i = height;
        } else if strategy != OverhangStrategy::LeadingIndel {
            for c in 1..=width {
                let score = self.edges[c].0;
                if score > best || (score == best && height.abs_diff(c) < end_i.abs_diff(end_j)) {
                    best = score;
                    end_i = height;
                    end_j = c;
                }
            }
        }
        Ok(calculate_cigar(
            |i, j| {
                let r = i - 1;
                let k = r % N;
                self.trace[(r / N) * stride + (j + k - 1)][k]
            },
            width,
            end_i,
            end_j,
            strategy,
            true,
        ))
    }
}
