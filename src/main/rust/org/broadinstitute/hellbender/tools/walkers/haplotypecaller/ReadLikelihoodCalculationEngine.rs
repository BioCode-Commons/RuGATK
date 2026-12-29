//! Short tandem repeats used for PCR-adjusted indel penalties.
#![allow(non_snake_case)]
use crate::tandem_utils::findNumberOfRepetitions;

pub const MAX_STR_UNIT_LENGTH: usize = 8;
pub const MAX_REPEAT_LENGTH: usize = 20;

/// Return the shortest repeated motif and its capped count at a read boundary.
/// At an internal boundary the forward motif determines the backward count,
/// even if a different motif repeats on the left.
pub fn findTandemRepeatUnits(readBases: &[u8], offset: usize) -> (&[u8], usize) {
    let (left, right) = readBases.split_at(offset + 1);
    if !right.is_empty() {
        // At an internal boundary Java always returns the forward unit.
        // Its backward count is the suffix count for that very unit: if
        // the units match, Java already counted it, and otherwise Java
        // recomputes it. In the one-base fallback, both counts are one
        // when the corresponding side has no repeated unit.
        let mut unit = &right[..1];
        let mut forward = 1;
        // The first copy is the candidate itself. Only a second complete
        // copy can select this length, so longer candidates cannot win.
        for len in 1..=MAX_STR_UNIT_LENGTH.min(right.len() / 2) {
            if right[0] == right[len] && right[1..len] == right[len + 1..2 * len] {
                unit = &right[..len];
                forward = 2 + findNumberOfRepetitions(unit, &right[2 * len..], true) as usize;
                break;
            }
        }
        let backward = findNumberOfRepetitions(unit, left, false) as usize;
        return (unit, (backward + forward).min(MAX_REPEAT_LENGTH));
    }
    // At the final base there is no forward unit. Preserve the original
    // backward-only search and its shortest-motif tie break.
    let mut unit = &left[offset..];
    let mut backward = 0;
    for len in 1..=MAX_STR_UNIT_LENGTH.min(left.len()) {
        let candidate = &left[left.len() - len..];
        backward = findNumberOfRepetitions(candidate, left, false) as usize;
        if backward > 1 {
            unit = candidate;
            break;
        }
    }
    (unit, backward.min(MAX_REPEAT_LENGTH))
}

pub const DEFAULT_EXPECTED_ERROR_RATE_PER_BASE: f64 = 0.02;

// Upstream lookup by unsigned base quality, clamped to Q1..Q40.
// Store just the mean and variance; the quality is the one-based row index.
pub(crate) const DYNAMIC_READ_QUAL_THRESH_LOOKUP_TABLE: [(f64, f64); 40] = [
    (5.996842844, 0.196616587),
    (5.870018422, 1.388545569),
    (5.401558531, 5.641990128),
    (4.818940919, 10.33176216),
    (4.218758304, 14.25799688),
    (3.646319832, 17.02880749),
    (3.122346753, 18.64537883),
    (2.654731979, 19.27521677),
    (2.244479156, 19.13584613),
    (1.88893867, 18.43922003),
    (1.583645342, 17.36842261),
    (1.3233807, 16.07088712),
    (1.102785365, 14.65952563),
    (0.916703025, 13.21718577),
    (0.760361881, 11.80207947),
    (0.629457387, 10.45304833),
    (0.520175654, 9.194183767),
    (0.42918208, 8.038657241),
    (0.353590663, 6.991779595),
    (0.290923699, 6.053379213),
    (0.23906788, 5.219610436),
    (0.196230431, 4.484302033),
    (0.160897421, 3.839943445),
    (0.131795374, 3.27839108),
    (0.1078567, 2.791361596),
    (0.088189063, 2.370765375),
    (0.072048567, 2.008921719),
    (0.058816518, 1.698687797),
    (0.047979438, 1.433525748),
    (0.039111985, 1.207526336),
    (0.031862437, 1.015402928),
    (0.025940415, 0.852465956),
    (0.021106532, 0.714585285),
    (0.017163711, 0.598145851),
    (0.013949904, 0.500000349),
    (0.011332027, 0.41742159),
    (0.009200898, 0.348056286),
    (0.007467036, 0.289881373),
    (0.006057179, 0.241163527),
    (0.004911394, 0.200422214),
];

pub fn log10MinTrueLikelihood(
    qualifiedReadLength: usize,
    maximumErrorPerBase: f64,
    capLikelihoods: bool,
) -> f64 {
    let maxErrorsForRead = (qualifiedReadLength as f64 * maximumErrorPerBase).ceil();
    let errors = if capLikelihoods && maxErrorsForRead > 2.0 {
        2.0
    } else {
        maxErrorsForRead
    };
    errors * -4.0
}

#[derive(Clone, Copy, Debug, PartialEq, Eq)]
pub enum Implementation {
    PairHMM,
    FlowBased,
    FlowBasedHMM,
}
