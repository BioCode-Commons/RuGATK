//! GATK VectorLoglessPairHMM. Preserve the GKL 0.9.1 precision switch,
//! initialization, lane arithmetic, two terminal sums and haplotype order.
#![allow(non_snake_case)]
use crate::{
    failure::HtsResult, n2_memory_pairhmm::Read, pairhmm_native::length,
    pairhmm_native_argument_collection::PairHMMNativeArgumentCollection, queryname_sam::exception,
};
use std::{collections::HashMap, sync::LazyLock, thread};

#[derive(Clone, Copy, Hash, PartialEq, Eq)]
pub struct Haplotype<'a> {
    pub bases: &'a [u8],
    pub reference: bool,
    pub uniquenessValue: i32,
}

pub struct IndexedHaplotypes<'a> {
    masks: Vec<Vec<u8>>,
    sharedPrefixes: Vec<PairPrefix>,
    restoreOrder: Vec<(usize, usize)>,
    indices: HashMap<Haplotype<'a>, usize>,
}

fn commonPrefix(a: &[u8], b: &[u8]) -> usize {
    // The initial deletion probability includes the full haplotype length.
    if a.len() != b.len() {
        return 0;
    }
    a.iter().zip(b).take_while(|(x, y)| x == y).count()
}

#[derive(Clone, Copy, Default)]
struct PairPrefix {
    common: usize,
    save: usize,
    resume: usize,
}

// A run has one checkpoint per read stripe. As the shared prefix grows
// we can extend a checkpoint in place, but we cannot rewind it. For each
// possible end, walk backwards to find the longest prefix still usable
// by every later pair in that run. The best plan may also start a new run.
fn planPrefixes(masks: &[Vec<u8>], pairs: &[[usize; 2]]) -> Vec<PairPrefix> {
    let mut plan: Vec<_> = pairs.iter().map(|&[a, b]| PairPrefix {
        common: commonPrefix(&masks[a], &masks[b]),
        ..PairPrefix::default()
    }).collect();
    if pairs.len() < 2 {
        return plan;
    }
    let boundaries: Vec<_> = pairs.windows(2).map(|p| {
        commonPrefix(&masks[p[0][0]], &masks[p[1][0]])
    }).collect();
    let joins: Vec<_> = boundaries.iter().zip(plan.windows(2)).map(|(&c, p)| {
        c.min(p[0].common).min(p[1].common)
    }).collect();
    let mut best = vec![(0usize, 0usize); pairs.len() + 1];
    for end in 1..=pairs.len() {
        best[end] = (best[end - 1].0, end - 1);
        let mut c = usize::MAX;
        let mut reused = 0;
        for start in (end.saturating_sub(32)..end - 1).rev() {
            c = c.min(joins[start]);
            if c < 12 {
                break;
            }
            reused += c;
            let saved = best[start].0 + reused;
            if saved > best[end].0 {
                best[end] = (saved, start);
            }
        }
    }
    let mut end = pairs.len();
    while end > 0 {
        let start = best[end].1;
        let mut c = usize::MAX;
        for i in (start..end - 1).rev() {
            c = c.min(joins[i]);
            plan[i + 1].resume = c;
        }
        for i in start..end - 1 {
            let save = plan[i + 1].resume;
            if save > plan[i].resume {
                plan[i].save = save;
            }
        }
        end = start;
    }
    plan
}

/// Every equal-length group sharing a prefix is contiguous in sorted order.
/// Join neighboring groups from longest to shortest prefix. Each group can
/// offer at most one unmatched member after all its deeper pairs are taken.
/// Thus a prefix shared by n haplotypes is reused floor(n/2) times.
fn pairHaplotypes(masks: &mut [Vec<u8>]) -> (Vec<PairPrefix>, Vec<(usize, usize)>) {
    let n = masks.len();
    if n < 3 {
        let plan = masks.chunks_exact(2).map(|p| PairPrefix {
            common: commonPrefix(&p[0], &p[1]),
            ..PairPrefix::default()
        }).collect();
        return (plan, Vec::new());
    }
    let mut sorted: Vec<_> = (0..n).collect();
    sorted.sort_unstable_by(|&a, &b| masks[a].len().cmp(&masks[b].len())
        .then_with(|| masks[a].cmp(&masks[b])).then(a.cmp(&b)));
    let mut edges: Vec<_> = sorted.windows(2).enumerate()
        .map(|(i, p)| (std::cmp::Reverse(commonPrefix(&masks[p[0]], &masks[p[1]])), i))
        .collect();
    edges.sort_unstable();
    // Only boundary entries are consulted when joining adjacent ranges.
    let mut groups: Vec<_> = sorted.iter().enumerate().map(|(i, &k)| (i, i, Some(k))).collect();
    let mut pairs = Vec::with_capacity(n / 2);
    for (_, i) in edges {
        let (left, _, a) = groups[i];
        let (_, right, b) = groups[i + 1];
        let unpaired = match (a, b) {
            (Some(x), Some(y)) => {
                pairs.push([x, y]);
                None
            }
            _ => a.or(b),
        };
        groups[left] = (left, right, unpaired);
        groups[right] = groups[left];
    }
    // Keep the pairings, placing adjacent prefixes together. No state
    // crosses a length change because commonPrefix then returns zero.
    pairs.sort_unstable_by(|a, b| {
        masks[a[0]].len().cmp(&masks[b[0]].len())
            .then_with(|| masks[a[0]].cmp(&masks[b[0]])).then(a.cmp(b))
    });
    let shared = planPrefixes(masks, &pairs);
    let mut order = Vec::with_capacity(n);
    order.extend(pairs.into_iter().flatten());
    order.extend(groups[0].2);
    // Record exchanges that would return a score row to initialization
    // order. Apply them backwards once to lay out the immutable inputs.
    let mut restore = Vec::with_capacity(n);
    for i in 0..n {
        while order[i] != i {
            let j = order[i];
            order.swap(i, j);
            restore.push((i, j));
        }
    }
    for &(i, j) in restore.iter().rev() {
        masks.swap(i, j);
    }
    (shared, restore)
}

// ConvertChar has zero-initialized entries except for C, T, G and N.
// A zero entry has the same matching behavior as A.
fn convert(base: u8) -> u8 {
    match base {
        b'C' => 2,
        b'T' => 4,
        b'G' => 8,
        b'N' => 15,
        _ => 1,
    }
}
const MIN_ACCEPTED: f32 = 1.0e-28;

#[cfg(any(target_arch = "x86_64", target_arch = "x86"))]
fn fusedKernelAvailable() -> bool {
    !cfg!(target_vendor = "apple")
        && std::is_x86_feature_detected!("avx512f")
        && std::is_x86_feature_detected!("avx512dq")
        && std::is_x86_feature_detected!("avx512bw")
        && std::is_x86_feature_detected!("avx512vl")
        && std::is_x86_feature_detected!("fma")
}

#[cfg(target_arch = "x86_64")]
#[macro_use]
#[path = "VectorLoglessPairHMM/avx512.rs"]
mod avx512;

macro_rules! precision {
    ($name:ident,$ty:ty,$initial:expr) => {
        mod $name {
            use super::*;
            type T = $ty;
            const INITIAL_CONSTANT: T = $initial;
            static PH2PR: LazyLock<[T; 128]> =
                LazyLock::new(|| std::array::from_fn(|q| (10.0 as T).powf(-(q as T) / 10.0)));
            static MATCH: LazyLock<Vec<T>> = LazyLock::new(|| {
                let mut table = Vec::with_capacity(128 * 129 / 2);
                for high in 0..128 {
                    for low in 0..=high {
                        // Context::initializeMatchToMatchProb uses a precision-
                        // specific Jacobian sum, then a double log1p and pow.
                        let a = -0.1 * (high as T);
                        let b = -0.1 * (low as T);
                        let diff = b - a;
                        let logsum = if diff >= 8.0 {
                            b
                        } else {
                            let k = (diff * 10000.0 + 0.5) as i32;
                            b + (1.0 + 10.0_f64.powf(-f64::from(k) * 0.0001)).log10() as T
                        };
                        // This is the literal in Context.h, not the full log10(e).
                        const INV_LN10: f64 = 0.434294;
                        let logmm = (-10.0f64.powf(logsum as f64).min(1.0)).ln_1p() * INV_LN10;
                        table.push(10.0f64.powf(logmm) as T);
                    }
                }
                table
            });
            // GKL enables FTZ on its worker threads. All inputs are nonnegative.
            // Flush subnormal intermediates locally, without changing MXCSR.
            #[inline(always)]
            fn ftz(v: T) -> T {
                if v < T::MIN_POSITIVE {
                    0.0
                } else {
                    v
                }
            }
            #[inline(always)]
            fn add_product<const FUSED: bool>(x: T, y: T, add: T) -> T {
                if FUSED {
                    ftz(x.mul_add(y, add))
                } else {
                    ftz(x * y) + add
                }
            }
            struct Prior {
                base: u8,
                values: [T; 2],
                mm: T,
                gapToMatch: T,
                ins: T,
                del: T,
                gap: T,
            }
            #[derive(Default)]
            pub(super) struct Kernel {
                prior: Vec<Prior>,
                row: Vec<[T; 3]>,
                #[cfg(target_arch = "x86_64")]
                stripe: Vec<[super::avx512::$name::Register; 3]>,
                #[cfg(target_arch = "x86_64")]
                packed: Vec<([super::avx512::$name::Register; 7], std::arch::x86_64::__m512i)>,
                #[cfg(target_arch = "x86_64")]
                checkpoints: Vec<super::avx512::Checkpoint<super::avx512::$name::Register>>,
            }
            impl Kernel {
                #[cfg(target_arch = "x86_64")]
                stripes!($name);
                pub(super) fn prepare(&mut self, read: Read<'_>) {
                    let errors = &*PH2PR;
                    let matches = &*MATCH;
                    #[cfg(target_arch = "x86_64")]
                    self.packed.clear();
                    #[cfg(target_arch = "x86_64")]
                    self.checkpoints.clear();
                    self.prior.clear();
                    self.prior
                        .extend(read.bases.iter().enumerate().map(|(i, &x)| {
                            let ins = usize::from(read.insertionGOP[i] & 127);
                            let del = usize::from(read.deletionGOP[i] & 127);
                            let high = ins.max(del);
                            let mm = matches[high * (high + 1) / 2 + ins.min(del)];
                            let gap = errors[usize::from(read.overallGCP[i] & 127)];
                            let q = errors[usize::from(read.quals[i] & 127)];
                            Prior {
                                base: convert(x),
                                values: [q / 3.0, 1.0 - q],
                                mm,
                                gapToMatch: 1.0 - gap,
                                ins: errors[ins],
                                del: errors[del],
                                gap,
                            }
                        }));
                }
                #[inline(always)]
                pub(super) fn compute_full_prob<const FUSED: bool>(&mut self, hap: &[u8]) -> T {
                    #[cfg(target_arch = "x86_64")]
                    if FUSED && std::is_x86_feature_detected!("avx512f") {
                        // SAFETY: computeAVX512 requires AVX512F, checked above.
                        return unsafe { self.computeAVX512([hap], PairPrefix::default())[0] };
                    }
                    let init = [0.0, 0.0, INITIAL_CONSTANT / hap.len() as T];
                    self.row.resize(hap.len() + 1, init);
                    self.row.fill(init);
                    for p in &self.prior {
                        let mut diag = std::mem::take(&mut self.row[0]);
                        let mut left = [0.0 as T; 3];
                        for (slot, &mask) in self.row[1..].iter_mut().zip(hap) {
                            let prior = p.values[usize::from(mask & p.base != 0)];
                            let above = *slot;
                            let partial =
                                add_product::<FUSED>(diag[1], p.gapToMatch, ftz(diag[0] * p.mm));
                            let prob = add_product::<FUSED>(diag[2], p.gapToMatch, partial);
                            let inserted =
                                add_product::<FUSED>(above[1], p.gap, ftz(above[0] * p.ins));
                            let deleted =
                                add_product::<FUSED>(left[2], p.gap, ftz(left[0] * p.del));
                            left = [ftz(prob * prior), inserted, deleted];
                            *slot = left;
                            diag = above;
                        }
                    }
                    let (mut sumM, mut sumX) = (0.0, 0.0);
                    for cell in &self.row[1..] {
                        sumM += cell[0];
                        sumX += cell[1];
                    }
                    sumM + sumX
                }
            }
            pub(super) fn log10(x: T) -> T {
                x.log10() - INITIAL_CONSTANT.log10()
            }
        }
    };
}

precision!(single, f32, f32::from_bits(247u32 << 23)); // 2^120
precision!(double, f64, f64::from_bits(2043u64 << 52)); // 2^1020

#[derive(Default)]
struct Worker {
    single: single::Kernel,
    double: double::Kernel,
}

impl Worker {
    #[inline(always)]
    fn score<const FUSED: bool>(
        &mut self,
        p: f32,
        read: Read<'_>,
        hap: &[u8],
        prepared: &mut bool,
    ) -> f64 {
        if p < MIN_ACCEPTED {
            if !*prepared {
                self.double.prepare(read);
                *prepared = true;
            }
            double::log10(self.double.compute_full_prob::<FUSED>(hap))
        } else {
            f64::from(single::log10(p))
        }
    }

    #[inline(always)]
    fn compute<const FUSED: bool>(
        &mut self,
        initialized: &IndexedHaplotypes<'_>,
        reads: &[Read<'_>],
        useDouble: bool,
        out: &mut [f64],
    ) {
        let haps = &initialized.masks;
        for (read, row) in reads.iter().copied().zip(out.chunks_exact_mut(haps.len())) {
            if useDouble {
                self.double.prepare(read);
            } else {
                self.single.prepare(read);
            }
            let mut haveDouble = useDouble;
            let mut start = 0;
            #[cfg(target_arch = "x86_64")]
            if FUSED && std::is_x86_feature_detected!("avx512f") {
                for ((h, out), &prefix) in haps
                    .chunks_exact(2)
                    .zip(row.chunks_exact_mut(2))
                    .zip(&initialized.sharedPrefixes)
                {
                    let pair = [h[0].as_slice(), h[1].as_slice()];
                    if useDouble {
                        // SAFETY: AVX512F was checked above.
                        let p = unsafe { self.double.computeAVX512(pair, prefix) };
                        out[0] = double::log10(p[0]);
                        out[1] = double::log10(p[1]);
                    } else {
                        // SAFETY: AVX512F was checked above.
                        let p = unsafe { self.single.computeAVX512(pair, prefix) };
                        for k in 0..2 {
                            out[k] = self.score::<FUSED>(p[k], read, pair[k], &mut haveDouble);
                        }
                    }
                    start += 2;
                }
            }
            for (hap, score) in haps[start..].iter().zip(&mut row[start..]) {
                let p = if useDouble {
                    0.0
                } else {
                    self.single.compute_full_prob::<FUSED>(hap)
                };
                *score = self.score::<FUSED>(p, read, hap, &mut haveDouble);
            }
            for &(i, j) in &initialized.restoreOrder {
                row.swap(i, j);
            }
        }
    }
    fn run(
        &mut self,
        initialized: &IndexedHaplotypes<'_>,
        reads: &[Read<'_>],
        useDouble: bool,
        out: &mut [f64],
    ) {
        #[cfg(any(target_arch = "x86_64", target_arch = "x86"))]
        if fusedKernelAvailable() {
            #[target_feature(enable = "fma")]
            fn fused(
                worker: &mut Worker,
                initialized: &IndexedHaplotypes<'_>,
                reads: &[Read<'_>],
                useDouble: bool,
                out: &mut [f64],
            ) {
                worker.compute::<true>(initialized, reads, useDouble, out)
            }
            // SAFETY: the feature required by fused is checked above.
            return unsafe { fused(self, initialized, reads, useDouble, out) };
        }
        self.compute::<false>(initialized, reads, useDouble, out);
    }
}

pub struct VectorLoglessPairHMM {
    useDoublePrecision: bool,
    threads: usize,
    workers: Vec<Worker>,
    mLogLikelihoodArray: Option<Vec<f64>>,
}

impl VectorLoglessPairHMM {
    pub(crate) fn is_supported() -> bool {
        #[cfg(any(target_arch = "x86_64", target_arch = "x86"))]
        let supported = std::is_x86_feature_detected!("avx");
        #[cfg(not(any(target_arch = "x86_64", target_arch = "x86")))]
        let supported = false;
        supported
    }

    /// This entrypoint models the vector implementation only. The original
    /// FASTEST_AVAILABLE fallback to LOGLESS_CACHING belongs in the caller.
    pub fn new(args: PairHMMNativeArgumentCollection, openMP: bool) -> HtsResult<Self> {
        let supported = Self::is_supported();
        if !supported {
            return Err(exception(
                "org.broadinstitute.hellbender.exceptions.UserException$HardwareFeatureException",
                if openMP {
                    "Machine does not support OpenMP AVX PairHMM."
                } else {
                    "Machine does not support AVX PairHMM."
                },
            ));
        }
        let threads = if openMP {
            (args.pairHmmNativeThreads.max(1) as usize)
                .min(thread::available_parallelism().map_or(1, usize::from))
        } else {
            1
        };
        Ok(Self {
            useDoublePrecision: args.useDoublePrecision,
            threads,
            workers: Vec::new(),
            mLogLikelihoodArray: None,
        })
    }

    pub fn initialize<'a>(&self, haplotypes: &[Haplotype<'a>]) -> IndexedHaplotypes<'a> {
        let mut indices = HashMap::with_capacity(haplotypes.len());
        let mut masks: Vec<Vec<u8>> = haplotypes
            .iter()
            .enumerate()
            .map(|(i, &h)| {
                indices.insert(h, i);
                h.bases.iter().copied().map(convert).collect()
            })
            .collect();
        #[cfg(target_arch = "x86_64")]
        let (sharedPrefixes, restoreOrder) = if fusedKernelAvailable() {
            pairHaplotypes(&mut masks)
        } else {
            (Vec::new(), Vec::new())
        };
        #[cfg(not(target_arch = "x86_64"))]
        let (sharedPrefixes, restoreOrder) = (Vec::new(), Vec::new());
        IndexedHaplotypes {
            masks,
            indices,
            sharedPrefixes,
            restoreOrder,
        }
    }

    pub fn getLogLikelihoodArray(&self) -> Option<&[f64]> {
        self.mLogLikelihoodArray.as_deref()
    }

    /// Native inputs follow the initialization order. The sample matrix can
    /// enumerate the same haplotypes in a different order.
    pub fn computeLog10Likelihoods<'a>(
        &mut self,
        initialized: &IndexedHaplotypes<'a>,
        alleles: &[Haplotype<'a>],
        processedReads: &[Read<'_>],
    ) -> HtsResult<Vec<Vec<f64>>> {
        let n = processedReads.len();
        let k = alleles.len();
        if n == 0 {
            return Ok(vec![Vec::new(); k]);
        }
        let count = length(n)?.wrapping_mul(length(k)?);
        if count < 0 {
            return Err(exception("java.lang.NegativeArraySizeException", count));
        }
        let haps = &initialized.masks;
        if haps.len() != k || k == 0 || count as usize / k != n || haps.iter().any(Vec::is_empty) {
            return Err(exception(
                "java.lang.IllegalArgumentException",
                "Invalid PairHMM input dimensions",
            ));
        }
        for r in processedReads {
            if [r.quals, r.insertionGOP, r.deletionGOP, r.overallGCP]
                .iter()
                .any(|x| x.len() != r.bases.len())
            {
                return Err(exception(
                    "java.lang.IllegalArgumentException",
                    "Invalid PairHMM read lengths",
                ));
            }
        }
        let flat = self.mLogLikelihoodArray.get_or_insert_with(Vec::new);
        flat.resize(count as usize, 0.0);
        // Matrix rows depend only on all five immutable input slices.
        // Compare the slices themselves, not hashes or just read bases.
        // A discovery-order index also preserves the first occurrence
        // independently of HashMap's iteration order.
        let mut unique = Vec::new();
        let mut order = Vec::new();
        if n > 1 {
            let mut index = HashMap::with_capacity(n);
            unique.reserve(n);
            order.reserve(n);
            for &read in processedReads {
                let key = [
                    read.bases,
                    read.quals,
                    read.insertionGOP,
                    read.deletionGOP,
                    read.overallGCP,
                ];
                let i = *index.entry(key).or_insert_with(|| {
                    let j = unique.len();
                    unique.push(read);
                    j
                });
                order.push(i);
            }
        }
        let processedReads = if n > 1 {
            unique.as_slice()
        } else {
            processedReads
        };
        let n = processedReads.len();
        let result = flat;
        let flat = &mut result[..n * k];
        let per = n.div_ceil(self.threads);
        let jobs = n.div_ceil(per);
        if self.workers.len() < jobs {
            self.workers.resize_with(jobs, Worker::default);
        }
        let double = self.useDoublePrecision;
        if jobs == 1 {
            self.workers[0].run(initialized, processedReads, double, flat);
        } else {
            thread::scope(|scope| {
                let mut work = self
                    .workers
                    .iter_mut()
                    .zip(processedReads.chunks(per))
                    .zip(flat.chunks_mut(per * k));
                let ((w, r), out) = work.next().unwrap();
                for ((worker, reads), chunk) in work {
                    scope.spawn(move || worker.run(initialized, reads, double, chunk));
                }
                w.run(initialized, r, double, out);
            });
        }
        // The source index is never greater than its output row.
        // Expanding backwards therefore never overwrites a needed row.
        let flat = result;
        if order.len() > n {
            for (row, &source) in order.iter().enumerate().rev() {
                if row != source {
                    flat.copy_within(source * k..(source + 1) * k, row * k);
                }
            }
        }
        alleles.iter().map(|a|{
            let &column=initialized.indices.get(a).ok_or_else(||{
                exception(
                    "java.lang.NullPointerException",
                    "Cannot invoke \"java.lang.Integer.intValue()\" because the return value of \"java.util.Map.get(Object)\" is null",
                )
            })?;
            Ok(flat.chunks_exact(k).map(|row|row[column]).collect())
        }).collect()
    }
}
