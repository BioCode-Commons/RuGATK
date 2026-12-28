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
    sharedPrefixes: Vec<usize>,
    indices: HashMap<Haplotype<'a>, usize>,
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

#[cfg(target_arch = "x86_64")]
#[macro_use]
#[path = "avx512.rs"]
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
                stripe: Vec<[std::arch::x86_64::__m128i; 3]>,
                #[cfg(target_arch = "x86_64")]
                packed: Vec<([super::avx512::$name::Register; 7], std::arch::x86_64::__m512i)>,
                #[cfg(target_arch = "x86_64")]
                readLength: usize,
            }
            impl Kernel {
                #[cfg(target_arch = "x86_64")]
                stripes!($name);
                pub(super) fn prepare<const FUSED: bool>(&mut self, read: Read<'_>) {
                    let errors = &*PH2PR;
                    let matches = &*MATCH;
                    let priors = read.bases.iter().enumerate().map(|(i, &x)| {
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
                    });
                    #[cfg(target_arch = "x86_64")]
                    if FUSED && std::is_x86_feature_detected!("avx512f") {
                        // SAFETY: the matching compute path checks the same feature.
                        return unsafe { self.prepareAVX512(priors) };
                    }
                    self.prior.clear();
                    self.prior.extend(priors);
                }
                #[inline(always)]
                pub(super) fn compute_full_prob<const FUSED: bool>(&mut self, hap: &[u8]) -> T {
                    #[cfg(target_arch = "x86_64")]
                    if FUSED && std::is_x86_feature_detected!("avx512f") {
                        // SAFETY: computeAVX512 requires AVX512F, checked above.
                        return unsafe { self.computeAVX512([hap], 0)[0] };
                    }
                    let init = [0.0, 0.0, INITIAL_CONSTANT / hap.len() as T];
                    self.row.clear();
                    self.row.resize(hap.len() + 1, init);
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
                self.double.prepare::<FUSED>(read);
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
                self.double.prepare::<FUSED>(read);
            } else {
                self.single.prepare::<FUSED>(read);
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
        if !cfg!(target_vendor = "apple")
            && std::is_x86_feature_detected!("avx512f")
            && std::is_x86_feature_detected!("avx512dq")
            && std::is_x86_feature_detected!("avx512bw")
            && std::is_x86_feature_detected!("avx512vl")
            && std::is_x86_feature_detected!("fma")
        {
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
    /// This entrypoint models the vector implementation only. The original
    /// FASTEST_AVAILABLE fallback to LOGLESS_CACHING belongs in the caller.
    pub fn new(args: PairHMMNativeArgumentCollection, openMP: bool) -> HtsResult<Self> {
        Self::tryNew(args, openMP).map_err(|reason| exception(
            "org.broadinstitute.hellbender.exceptions.UserException$HardwareFeatureException",
            reason,
        ))
    }

    // Keep a hardware error distinct from later scoring or file errors.
    // The caller can handle FASTEST_AVAILABLE without parsing exception text.
    pub(crate) fn tryNew(
        args: PairHMMNativeArgumentCollection,
        openMP: bool,
    ) -> Result<Self, &'static str> {
        #[cfg(any(target_arch = "x86_64", target_arch = "x86"))]
        let supported = std::is_x86_feature_detected!("avx");
        #[cfg(not(any(target_arch = "x86_64", target_arch = "x86")))]
        let supported = false;
        if !supported {
            return Err(if openMP {
                "Machine does not support OpenMP AVX PairHMM."
            } else {
                "Machine does not support AVX PairHMM."
            });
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
        let masks: Vec<Vec<u8>> = haplotypes
            .iter()
            .enumerate()
            .map(|(i, &h)| {
                indices.insert(h, i);
                h.bases.iter().copied().map(convert).collect()
            })
            .collect();
        // Initial deletion probabilities depend on the full haplotype
        // length. Only equal-length inputs may share prefix states.
        let sharedPrefixes = masks
            .chunks_exact(2)
            .map(|pair| {
                if pair[0].len() != pair[1].len() {
                    return 0;
                }
                pair[0]
                    .iter()
                    .zip(&pair[1])
                    .take_while(|(x, y)| x == y)
                    .count()
            })
            .collect();
        IndexedHaplotypes {
            masks,
            indices,
            sharedPrefixes,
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
        self.computeLog10LikelihoodRows(initialized, alleles, processedReads, None)
    }

    // Only the enclosing likelihood engine supplies scratch space. A direct
    // API call retains the complete read-major array for getLogLikelihoodArray.
    pub(crate) fn computeLog10LikelihoodRows<'a>(
        &mut self,
        initialized: &IndexedHaplotypes<'a>,
        alleles: &[Haplotype<'a>],
        processedReads: &[Read<'_>],
        scratch: Option<&mut Vec<f64>>,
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
        // Hash and compare all five immutable slices through a borrowed
        // Read. Keep the input as-is until the first duplicate, so distinct
        // reads require neither a second read list nor a permutation.
        let mut unique = Vec::new();
        let mut order = Vec::new();
        if n > 1 {
            use std::collections::hash_map::Entry;
            let mut index = HashMap::with_capacity(n);
            for (row, read) in processedReads.iter().enumerate() {
                let source = match index.entry(read) {
                    Entry::Vacant(entry) if order.is_empty() => {
                        entry.insert(row);
                        continue;
                    }
                    Entry::Vacant(entry) => {
                        let source = unique.len();
                        entry.insert(source);
                        unique.push(*read);
                        source
                    }
                    Entry::Occupied(entry) => {
                        if order.is_empty() {
                            unique.reserve(n - 1);
                            unique.extend_from_slice(&processedReads[..row]);
                            order.reserve(n - row);
                        }
                        *entry.get()
                    }
                };
                // Store a score offset once for all allele columns.
                order.push(source * k);
            }
        }
        let processedReads = if order.is_empty() {
            processedReads
        } else {
            unique.as_slice()
        };
        let total = n;
        let n = processedReads.len();
        let retainArray = scratch.is_none();
        let result = match scratch {
            Some(workspace) => workspace,
            None => self.mLogLikelihoodArray.get_or_insert_with(Vec::new),
        };
        result.resize(if retainArray { count as usize } else { n * k }, 0.0);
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
        let flat = result;
        if retainArray {
            // The public array must include duplicates. Expand backwards,
            // so no later copy clobbers a source still needed by this pass.
            let mut target = flat.len();
            for &source in order.iter().rev() {
                target -= k;
                flat.copy_within(source..source + k, target);
            }
            order.clear();
        }

        // The prefix is already in read order. For the private engine
        // transpose the remaining unique scores directly into their final
        // columns, without expanding a second read-major matrix.
        let prefix = &flat[..(total - order.len()) * k];
        alleles.iter().map(|a| {
            let &column = initialized.indices.get(a).ok_or_else(|| {
                exception(
                    "java.lang.NullPointerException",
                    "Cannot invoke \"java.lang.Integer.intValue()\" because the return value of \"java.util.Map.get(Object)\" is null",
                )
            })?;
            let mut values = Vec::with_capacity(total);
            values.extend(prefix.chunks_exact(k).map(|row| row[column]));
            values.extend(order.iter().map(|&source| flat[source + column]));
            Ok(values)
        }).collect()
    }
}
