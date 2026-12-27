//! Symmetric DUST masking. The returned intervals use zero-based inclusive offsets.
#![allow(non_snake_case)]

use crate::{
    failure::{Failure, HtsResult},
    queryname_sam::{exception, sam_error},
    read_transformer::ReadTransformer,
};
use ruhtsjdk::htsjdk::samtools::SAMRecord;
use rupicard_jdk::java::util::random::Random;
use std::collections::VecDeque;

pub struct DUSTReadTransformer {
    MASK_PHRED: i32,
    W: i32,
    T: f64,
}

#[derive(Clone, Copy)]
struct PStruct {
    start: i32,
    finish: i32,
    score: f64,
}

type IntTuple = (i32, i32);

impl ReadTransformer for DUSTReadTransformer {
    fn apply(&self, read: &mut SAMRecord) -> HtsResult<()> {
        let bases = read
            .tryGetReadBases()
            .map_err(sam_error)?
            .unwrap_or_default();
        let res = Self::runDUST(read, bases, self.W, self.T)?;
        let mut q_new = bases.to_vec();
        let len = q_new.len();
        for &(a, b) in &res {
            q_new[a as usize..=b as usize].fill(b'N');
        }
        read.setReadBasesArray(q_new);

        let qualities = read
            .tryGetBaseQualities()
            .map_err(sam_error)?
            .unwrap_or_default();
        if qualities.len() == len {
            let mut qual_new = qualities.to_vec();
            for &(a, b) in &res {
                qual_new[a as usize..=b as usize].fill(self.MASK_PHRED as u8);
            }
            // SAMRecordToGATKReadAdapter validates signed bytes after setBases.
            if let Some(&b) = qual_new.iter().find(|&&b| (b as i8) < 0) {
                return Err(exception(
                    "java.lang.IllegalArgumentException",
                    format!("Base quality score {} is invalid", b as i8),
                ));
            }
            read.setBaseQualitiesArray(qual_new);
        }
        Ok(())
    }
}

impl DUSTReadTransformer {
    pub fn new(dust_mask: i32, dust_w: i32, dust_t: f64) -> Self {
        Self {
            MASK_PHRED: dust_mask,
            W: dust_w,
            T: dust_t,
        }
    }

    pub fn sDUST(read: &SAMRecord, window: i32, tscore: f64) -> HtsResult<Vec<(i32, i32)>> {
        let bases = read
            .tryGetReadBases()
            .map_err(sam_error)?
            .unwrap_or_default();
        Self::runDUST(read, bases, window, tscore)
    }

    fn runDUST(
        read: &SAMRecord,
        bases: &[u8],
        window: i32,
        tscore: f64,
    ) -> HtsResult<Vec<IntTuple>> {
        // Encode in read order before shifting the first window. Only ambiguous
        // bases draw from the per-read java.util.Random stream.
        let mut rng = None;
        let mut triplets = Vec::with_capacity(bases.len().saturating_sub(2));
        let (mut b1, mut b2) = (0, 0);
        for (i, &base) in bases.iter().enumerate() {
            let b3 = match base {
                b'A' | b'a' => 0,
                b'T' | b't' => 1,
                b'C' | b'c' => 2,
                b'G' | b'g' => 3,
                _ => {
                    if !matches!(base, b'N' | b'n') {
                        let name = read.tryGetReadName().map_err(sam_error)?.unwrap_or("null");
                        // Java casts signed byte to char, producing U+FF80..U+FFFF
                        // for negative bytes. Neither range contains surrogates.
                        let ch = char::from_u32(u32::from(base as i8 as u16)).unwrap();
                        eprintln!("Invalid base {ch} in read {name}, assigning to random base.");
                    }
                    rng.get_or_insert_with(|| Random::new(0))
                        .nextIntBounded(4)
                        .map_err(|e| Failure(3, e.to_string()))? as u8
                }
            };
            if i >= 2 {
                triplets.push(Self::triplet(b1, b2, b3));
            }
            (b1, b2) = (b2, b3);
        }

        let mut final_intervals = Vec::new();
        let mut perfect_intervals = VecDeque::new();
        let mut triplet_count_suffix = [0i16; 64];
        let mut triplet_count_window = [0i16; 64];
        let mut running_score_suffix = 0i32;
        let mut running_score_window = 0i32;
        let mut L = 0usize;
        let mut first = 0usize;

        for (k, &t) in triplets.iter().enumerate() {
            let wfinish = (k + 2) as i32;
            let wstart = wfinish.wrapping_sub(window).wrapping_add(1).max(0);
            Self::save_masked_regions(&mut perfect_intervals, &mut final_intervals, wstart);

            // SHIFT_WINDOW. The previous window is triplets[first..k].
            if (k - first) as i32 >= window.wrapping_sub(2) {
                if first == k {
                    return Err(Failure(3, "java.util.NoSuchElementException".into()));
                }
                let s = triplets[first] as usize;
                first += 1;
                triplet_count_window[s] = triplet_count_window[s].wrapping_sub(1);
                running_score_window =
                    running_score_window.wrapping_sub(i32::from(triplet_count_window[s]));
                if L > k - first {
                    L -= 1;
                    triplet_count_suffix[s] = triplet_count_suffix[s].wrapping_sub(1);
                    running_score_suffix =
                        running_score_suffix.wrapping_sub(i32::from(triplet_count_suffix[s]));
                }
            }
            let window_triplets = &triplets[first..=k];
            let t = t as usize;
            L += 1;
            running_score_window =
                running_score_window.wrapping_add(i32::from(triplet_count_window[t]));
            triplet_count_window[t] = triplet_count_window[t].wrapping_add(1);
            running_score_suffix =
                running_score_suffix.wrapping_add(i32::from(triplet_count_suffix[t]));
            triplet_count_suffix[t] = triplet_count_suffix[t].wrapping_add(1);
            if f64::from(i32::from(triplet_count_suffix[t]) * 10) > 2.0 * tscore {
                loop {
                    let s = window_triplets[window_triplets.len() - L] as usize;
                    triplet_count_suffix[s] = triplet_count_suffix[s].wrapping_sub(1);
                    running_score_suffix =
                        running_score_suffix.wrapping_sub(i32::from(triplet_count_suffix[s]));
                    L -= 1;
                    if s == t {
                        break;
                    }
                }
            }

            if f64::from(running_score_window.wrapping_mul(10)) > L as f64 * tscore {
                // FIND_PERFECT. cursor is the Java ListIterator's nextIndex,
                // while perf retains the item returned by its previous next().
                let mut c = triplet_count_suffix;
                let mut r = running_score_suffix;
                let mut perf = perfect_intervals.front().copied();
                let mut cursor = perf.is_some() as usize;
                let mut max_score = 0.0f64;
                for i in (0..window_triplets.len() - L).rev() {
                    let t = window_triplets[i] as usize;
                    r = r.wrapping_add(i32::from(c[t]));
                    c[t] = c[t].wrapping_add(1);
                    let new_score = f64::from(r) / (window_triplets.len() - i - 1) as f64;
                    if new_score * 10.0 > tscore {
                        let start = (i as i32).wrapping_add(wstart);
                        while let Some(p) = perf {
                            if p.start < start {
                                break;
                            }
                            max_score = max_score.max(p.score);
                            perf = perfect_intervals.get(cursor).copied();
                            cursor += perf.is_some() as usize;
                        }
                        if new_score >= max_score {
                            max_score = new_score;
                            let new_perf = PStruct {
                                start,
                                finish: (window_triplets.len() as i32 + 1).wrapping_add(wstart),
                                score: new_score,
                            };
                            // previous(), add(), then next() when possible,
                            // including when the previous scan exhausted perf.
                            cursor = cursor.saturating_sub(1);
                            perfect_intervals.insert(cursor, new_perf);
                            cursor += 1;
                            if cursor < perfect_intervals.len() {
                                cursor += 1;
                            }
                        }
                    }
                }
            }
        }

        let mut wstart = (bases.len() as i32)
            .wrapping_sub(window)
            .wrapping_add(1)
            .max(0);
        while !perfect_intervals.is_empty() {
            Self::save_masked_regions(&mut perfect_intervals, &mut final_intervals, wstart);
            wstart = wstart.wrapping_add(1);
        }
        Ok(final_intervals)
    }

    fn save_masked_regions(
        perfect_intervals: &mut VecDeque<PStruct>,
        final_intervals: &mut Vec<IntTuple>,
        wstart: i32,
    ) {
        let Some(&p1) = perfect_intervals.back() else {
            return;
        };
        if p1.start < wstart {
            match final_intervals.last_mut() {
                Some(rt) if p1.start < rt.1.wrapping_add(1) => rt.1 = rt.1.max(p1.finish),
                _ => final_intervals.push((p1.start, p1.finish)),
            }
            while perfect_intervals.back().is_some_and(|p| p.start < wstart) {
                perfect_intervals.pop_back();
            }
        }
    }

    fn triplet(b1: u8, b2: u8, b3: u8) -> u8 {
        b1 | (b2 << 2) | (b3 << 4)
    }
}
