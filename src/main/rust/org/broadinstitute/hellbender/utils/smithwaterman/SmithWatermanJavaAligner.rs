//! GATK 4.7.0.0 scalar affine-gap aligner.
//!
//! [SmithWatermanJavaAligner.java](https://github.com/broadinstitute/gatk/blob/0cde69eed30339f5978cbb1ac6e5cf3662f9e1f8/src/main/java/org/broadinstitute/hellbender/utils/smithwaterman/SmithWatermanJavaAligner.java)

#[path = "SmithWatermanAlignment.rs"]
mod alignment;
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
    validate(reference, alternate, p)?;
    if matches!(
        strategy,
        OverhangStrategy::SoftClip | OverhangStrategy::Ignore
    ) {
        if let Some(offset) = reference
            .windows(alternate.len())
            .rposition(|candidate| candidate == alternate)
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
    let matrix = calculate_matrix(reference, alternate, p, strategy, true)?;
    Ok(calculate_cigar(&matrix, strategy))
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
    let matrix = calculate_matrix(reference, alternate, p, strategy, false)?;
    let (i, j) = matrix.endpoint(strategy);
    Ok(matrix.scores[i * matrix.width + j])
}

struct Matrix {
    height: usize,
    width: usize,
    scores: Vec<i32>,
    backtrack: Vec<i32>,
}

impl Matrix {
    fn endpoint(&self, strategy: OverhangStrategy) -> (usize, usize) {
        let bottom = self.height - 1;
        let right = self.width - 1;
        if strategy == OverhangStrategy::Indel {
            return (bottom, right);
        }

        // Keep the last right-edge maximum; only replace it on a bottom-edge
        // tie when the candidate is strictly closer to the main diagonal.
        let mut i = 1;
        let mut j = right;
        let mut best = self.scores[self.width + right];
        for r in 2..=bottom {
            let score = self.scores[r * self.width + right];
            if score >= best {
                i = r;
                best = score;
            }
        }
        if strategy != OverhangStrategy::LeadingIndel {
            for c in 1..=right {
                let score = self.scores[bottom * self.width + c];
                if score > best || (score == best && bottom.abs_diff(c) < i.abs_diff(j)) {
                    i = bottom;
                    j = c;
                    best = score;
                }
            }
        }
        (i, j)
    }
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

fn zero_matrix(size: usize) -> Result<Vec<i32>, &'static str> {
    let mut result = Vec::new();
    result
        .try_reserve_exact(size)
        .map_err(|_| "alignment matrix is too large")?;
    result.resize(size, 0);
    Ok(result)
}

fn calculate_matrix(
    reference: &[u8],
    alternate: &[u8],
    p: Parameters,
    strategy: OverhangStrategy,
    traceback: bool,
) -> Result<Matrix, &'static str> {
    let height = reference.len() + 1;
    let width = alternate.len() + 1;
    let size = width
        .checked_mul(height)
        .ok_or("alignment matrix dimension overflow")?;
    let mut scores = zero_matrix(size)?;
    let mut backtrack = if traceback {
        zero_matrix(size)?
    } else {
        Vec::new()
    };

    if matches!(
        strategy,
        OverhangStrategy::Indel | OverhangStrategy::LeadingIndel
    ) {
        scores[1] = p.gap_open_penalty;
        for j in 2..width {
            scores[j] = scores[j - 1].wrapping_add(p.gap_extend_penalty);
        }
        scores[width] = p.gap_open_penalty;
        for i in 2..height {
            scores[i * width] = scores[(i - 1) * width].wrapping_add(p.gap_extend_penalty);
        }
    }
    let mut vertical = vec![Gap::INITIAL; width];
    for (r, &ref_base) in reference.iter().enumerate() {
        let i = r + 1;
        let mut horizontal = Gap::INITIAL;
        for (c, &alt_base) in alternate.iter().enumerate() {
            let j = c + 1;
            let k = i * width + j;
            let substitution = if ref_base == alt_base {
                p.match_value
            } else {
                p.mismatch_penalty
            };
            let diagonal = scores[k - width - 1].wrapping_add(substitution);
            vertical[j].advance(scores[k - width], p);
            horizontal.advance(scores[k - 1], p);
            // Ties prefer a diagonal move, then a horizontal move, then vertical.
            let (winner, step) = if diagonal >= vertical[j].score && diagonal >= horizontal.score {
                (diagonal, 0)
            } else if horizontal.score >= vertical[j].score {
                (horizontal.score, -horizontal.len)
            } else {
                (vertical[j].score, vertical[j].len)
            };
            scores[k] = winner.max(-100_000_000);
            if traceback {
                backtrack[k] = step;
            }
        }
    }
    Ok(Matrix {
        height,
        width,
        scores,
        backtrack,
    })
}

fn calculate_cigar(matrix: &Matrix, strategy: OverhangStrategy) -> Alignment {
    use Operator::{Deletion, Insertion, Match, SoftClip};
    let (mut i, mut j) = matrix.endpoint(strategy);
    let mut cigar = Vec::new();
    let mut length = matrix.width - 1 - j;
    if length > 0 && strategy == OverhangStrategy::SoftClip {
        cigar.push(CigarElement {
            length,
            operator: SoftClip,
        });
        length = 0;
    }
    let mut operator = Match;
    while i > 0 && j > 0 {
        let step = matrix.backtrack[i * matrix.width + j];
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

#[cfg(test)]
#[path = "../../../../../../../test/rust/org/broadinstitute/hellbender/utils/smithwaterman/SmithWatermanJavaAlignerUnitTest.rs"]
mod tests;
