//! GATK 4.7.0.0 scalar affine-gap aligner.
//!
//! [SmithWatermanJavaAligner.java](https://github.com/broadinstitute/gatk/blob/0cde69eed30339f5978cbb1ac6e5cf3662f9e1f8/src/main/java/org/broadinstitute/hellbender/utils/smithwaterman/SmithWatermanJavaAligner.java)

#[path = "SmithWatermanAlignment.rs"]
mod alignment;
#[cfg(target_arch = "x86_64")]
#[path = "SmithWatermanJavaAligner/avx2.rs"]
mod avx2;
#[path = "SmithWatermanAlignmentConstants.rs"]
mod constants;
pub use alignment::{Alignment, CigarElement, Operator};
pub use constants::*;

#[derive(Clone, Copy, Debug)]
pub struct Parameters {
    pub match_value: i32,
    pub mismatch_penalty: i32,
    pub gap_open_penalty: i32,
    pub gap_extend_penalty: i32,
}

impl Parameters {
    pub const fn new(
        match_value: i32,
        mismatch_penalty: i32,
        gap_open_penalty: i32,
        gap_extend_penalty: i32,
    ) -> Self {
        Self {
            match_value,
            mismatch_penalty,
            gap_open_penalty,
            gap_extend_penalty,
        }
    }
}

#[derive(Clone, Copy, Debug, Eq, PartialEq)]
pub enum OverhangStrategy {
    SoftClip,
    Ignore,
    Indel,
    LeadingIndel,
}

/// Per-assembler selection. The default keeps the existing automatic Rust
/// dispatch. JAVA and AVX_ENABLED select a kernel for every non-exact match.
#[allow(non_camel_case_types)]
#[derive(Clone, Copy, Debug, Default, Eq, PartialEq)]
pub enum Implementation {
    #[default]
    FASTEST_AVAILABLE,
    AVX_ENABLED,
    JAVA,
}

impl Implementation {
    pub const HARDWARE_ERROR: &'static str = "Machine does not support AVX SmithWaterman.";

    pub fn supported(self) -> bool {
        if self != Self::AVX_ENABLED {
            return true;
        }
        #[cfg(target_arch = "x86_64")]
        {
            std::is_x86_feature_detected!("avx") && std::is_x86_feature_detected!("avx2")
        }
        #[cfg(not(target_arch = "x86_64"))]
        {
            false
        }
    }

    pub fn align(
        self,
        reference: &[u8],
        alternate: &[u8],
        p: Parameters,
        strategy: OverhangStrategy,
    ) -> Result<Alignment, &'static str> {
        Workspace::new(self).align(reference, alternate, p, strategy)
    }
}

fn validate(reference: &[u8], alternate: &[u8], p: Parameters) -> Result<(), &'static str> {
    if reference.is_empty() || alternate.is_empty() {
        return Err("the reference and alternate must both be nonempty");
    }
    if reference.len() >= i32::MAX as usize || alternate.len() >= i32::MAX as usize {
        return Err("sequence exceeds GATK's signed coordinate range");
    }
    if p.match_value < 0
        || p.mismatch_penalty > 0
        || p.gap_open_penalty > 0
        || p.gap_extend_penalty > 0
    {
        return Err("match score must be nonnegative and penalties nonpositive");
    }
    Ok(())
}

/// Produces GATK's CIGAR and signed alignment offset.
pub fn align(
    reference: &[u8],
    alternate: &[u8],
    p: Parameters,
    strategy: OverhangStrategy,
) -> Result<Alignment, &'static str> {
    Workspace::default().align(reference, alternate, p, strategy)
}

/// Returns the endpoint score in GATK's dynamic programming matrix.
/// INDEL uses the bottom right corner, LEADING_INDEL uses the right edge,
/// and SOFTCLIP/IGNORE maximize over the bottom and right edges.
pub fn score(
    reference: &[u8],
    alternate: &[u8],
    p: Parameters,
    strategy: OverhangStrategy,
) -> Result<i32, &'static str> {
    validate(reference, alternate, p)?;
    Workspace::default()
        .calculate_matrix::<false>(reference, alternate, p, strategy)
        .map(|(_, _, score)| score)
}

#[derive(Clone, Copy)]
struct Gap {
    score: i32,
    len: i32,
}

impl Gap {
    const INITIAL: Self = Self {
        score: i32::MIN / 2,
        len: 0,
    };

    fn advance(&mut self, previous: i32, p: Parameters) {
        let opened = previous.wrapping_add(p.gap_open_penalty);
        let extended = self.score.wrapping_add(p.gap_extend_penalty);
        if opened > extended {
            self.score = opened;
            self.len = 1;
        } else {
            self.score = extended;
            self.len += 1;
        }
    }
}

/// Retain one score row and the moves needed for traceback. A new read
/// resets both the penalty boundary and the right-edge maximum.
#[derive(Default)]
pub(crate) struct Workspace {
    implementation: Implementation,
    #[cfg(target_arch = "x86_64")]
    stripes: avx2::Scratch,
    scores: Vec<i32>,
    vertical: Vec<Gap>,
    backtrack: Vec<i32>,
}

impl Workspace {
    pub(crate) fn new(implementation: Implementation) -> Self {
        Self { implementation, ..Self::default() }
    }

    pub(crate) fn align(
        &mut self,
        reference: &[u8],
        alternate: &[u8],
        p: Parameters,
        strategy: OverhangStrategy,
    ) -> Result<Alignment, &'static str> {
        if !self.implementation.supported() {
            return Err(Implementation::HARDWARE_ERROR);
        }
        if reference.is_empty() || alternate.is_empty() {
            match self.implementation {
                Implementation::JAVA => return Err(
                    "Non-null, non-empty sequences are required for the Smith-Waterman calculation",
                ),
                Implementation::AVX_ENABLED => return Err("Cannot align empty sequences"),
                Implementation::FASTEST_AVAILABLE => {}
            }
        }
        validate(reference, alternate, p)?;
        if matches!(
            strategy,
            OverhangStrategy::SoftClip | OverhangStrategy::Ignore
        ) {
            // Exact matches are rightmost first. Checking both ends keeps
            // the common non-matching window out of a full slice comparison.
            let last = alternate.len() - 1;
            if let Some(offset) = reference
                .windows(alternate.len())
                .rposition(|w| w[0] == alternate[0] && w[last] == alternate[last] && w == alternate)
            {
                return Ok(Alignment {
                    cigar: vec![CigarElement {
                        length: alternate.len(),
                        operator: Operator::Match,
                    }],
                    alignment_offset: offset as i32,
                });
            }
        }
        #[cfg(target_arch = "x86_64")]
        if self.implementation == Implementation::AVX_ENABLED {
            // IntelSmithWaterman 0.9.1 imposes the limits after GATK's
            // SWNativeAlignerWrapper has looked for an exact match.
            if reference.len() > 32_767 || alternate.len() > 32_767 {
                return Err("Sequences exceed maximum length of 32767 bytes");
            }
            if p.match_value > 65_536 {
                return Err("Match value parameter exceed maximum value of 65536");
            }
            // SAFETY: supported() checked AVX and AVX2 before the shortcut.
            return unsafe { self.stripes.align(reference, alternate, p, strategy) };
        }
        #[cfg(target_arch = "x86_64")]
        if self.implementation == Implementation::FASTEST_AVAILABLE
            && strategy == OverhangStrategy::SoftClip
            && reference.len() >= 16
            && alternate.len() >= 16
            && std::is_x86_feature_detected!("avx2")
        {
            // SAFETY: the guarded function requires AVX2. Its array access
            // and integer conversions use safe intrinsics and checked slices.
            return unsafe { self.stripes.align(reference, alternate, p, strategy) };
        }
        let (i, j, _) = self.calculate_matrix::<true>(reference, alternate, p, strategy)?;
        Ok(calculate_cigar(
            |i, j| self.backtrack[(i - 1) * alternate.len() + j - 1],
            alternate.len(),
            i,
            j,
            strategy,
        ))
    }

    fn calculate_matrix<const TRACE: bool>(
        &mut self,
        reference: &[u8],
        alternate: &[u8],
        p: Parameters,
        strategy: OverhangStrategy,
    ) -> Result<(usize, usize, i32), &'static str> {
        let height = reference.len();
        let width = alternate.len();
        self.backtrack.clear();
        if TRACE {
            let size = height
                .checked_mul(width)
                .ok_or("alignment matrix dimension overflow")?;
            self.backtrack
                .try_reserve(size)
                .map_err(|_| "alignment matrix is too large")?;
        }
        self.scores.clear();
        self.scores
            .try_reserve(width)
            .map_err(|_| "alignment matrix is too large")?;
        self.vertical.clear();
        self.vertical
            .try_reserve(width)
            .map_err(|_| "alignment matrix is too large")?;
        self.vertical.resize(width, Gap::INITIAL);
        let penalize = matches!(
            strategy,
            OverhangStrategy::Indel | OverhangStrategy::LeadingIndel
        );
        if penalize {
            let mut cost = p.gap_open_penalty;
            for _ in 0..width {
                self.scores.push(cost);
                cost = cost.wrapping_add(p.gap_extend_penalty);
            }
        } else {
            self.scores.resize(width, 0);
        }
        let mut first_column = 0i32;
        let mut best = i32::MIN;
        let mut i = 0;
        let mut j = width;
        for (r, &ref_base) in reference.iter().enumerate() {
            let mut previous = first_column;
            if penalize {
                first_column = if r == 0 {
                    p.gap_open_penalty
                } else {
                    first_column.wrapping_add(p.gap_extend_penalty)
                };
            }
            let mut left = first_column;
            let mut horizontal = Gap::INITIAL;
            for ((cell, vertical), &alt_base) in self
                .scores
                .iter_mut()
                .zip(&mut self.vertical)
                .zip(alternate)
            {
                let substitution = if ref_base == alt_base {
                    p.match_value
                } else {
                    p.mismatch_penalty
                };
                let diagonal = previous.wrapping_add(substitution);
                previous = *cell;
                vertical.advance(previous, p);
                horizontal.advance(left, p);
                // Preserve diagonal, horizontal, vertical tie priority.
                let (winner, step) = if diagonal >= vertical.score && diagonal >= horizontal.score {
                    (diagonal, 0)
                } else if horizontal.score >= vertical.score {
                    (horizontal.score, -horizontal.len)
                } else {
                    (vertical.score, vertical.len)
                };
                left = winner.max(-100_000_000);
                *cell = left;
                if TRACE {
                    self.backtrack.push(step);
                }
            }
            if left >= best {
                i = r + 1;
                best = left;
            }
        }
        if strategy == OverhangStrategy::Indel {
            return Ok((height, width, self.scores[width - 1]));
        }
        if strategy != OverhangStrategy::LeadingIndel {
            for (k, &score) in self.scores.iter().enumerate() {
                let c = k + 1;
                if score > best || (score == best && height.abs_diff(c) < i.abs_diff(j)) {
                    best = score;
                    i = height;
                    j = c;
                }
            }
        }
        Ok((i, j, best))
    }
}

fn calculate_cigar(
    step_at: impl Fn(usize, usize) -> i32,
    width: usize,
    mut i: usize,
    mut j: usize,
    strategy: OverhangStrategy,
) -> Alignment {
    use Operator::{Deletion, Insertion, Match, SoftClip};
    let mut cigar = Vec::new();
    let mut length = width - j;
    if length > 0 && strategy == OverhangStrategy::SoftClip {
        cigar.push(CigarElement {
            length,
            operator: SoftClip,
        });
        length = 0;
    }
    let mut operator = Match;
    while i > 0 && j > 0 {
        let step = step_at(i, j);
        let (new_operator, distance) = if step > 0 {
            i -= step as usize;
            (Deletion, step as usize)
        } else if step < 0 {
            j -= (-step) as usize;
            (Insertion, (-step) as usize)
        } else {
            i -= 1;
            j -= 1;
            (Match, 1)
        };
        if new_operator != operator {
            if length > 0 {
                cigar.push(CigarElement { length, operator });
            }
            operator = new_operator;
            length = 0;
        }
        length += distance;
    }

    if strategy == OverhangStrategy::Ignore {
        length += j;
    }
    cigar.push(CigarElement { length, operator });
    let alignment_offset = match strategy {
        OverhangStrategy::SoftClip => {
            if j > 0 {
                cigar.push(CigarElement {
                    length: j,
                    operator: SoftClip,
                });
            }
            i as i32
        }
        OverhangStrategy::Ignore => i as i32 - j as i32,
        OverhangStrategy::Indel | OverhangStrategy::LeadingIndel => {
            if i > 0 {
                cigar.push(CigarElement {
                    length: i,
                    operator: Deletion,
                });
            } else if j > 0 {
                cigar.push(CigarElement {
                    length: j,
                    operator: Insertion,
                });
            }
            0
        }
    };
    cigar.reverse();
    Alignment {
        cigar,
        alignment_offset,
    }
}
