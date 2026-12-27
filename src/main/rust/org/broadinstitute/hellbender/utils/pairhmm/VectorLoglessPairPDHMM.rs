//! PD matrix dispatch for the GKL 0.9.1 arithmetic orders. The lane width
//! determines rounding even when individual pairs are evaluated serially.
#![allow(non_snake_case)]
use crate::{
    failure::{Failure, HtsResult},
    logless_pd_pairhmm::{matchingBases, LoglessPDPairHMM, Read},
    pairhmm_model_native::{matchToMatchLog10, Transitions},
    pairhmm_native::length,
    pd_pairhmm_native::{findMaxAlleleLength, findMaxReadLength, Allele, ProcessedRead},
    pd_pairhmm_native_argument_collection::{
        AVXLevel, OpenMPSetting, PDPairHMMNativeArgumentCollection,
    },
    queryname_sam::exception,
    simple_interval::Locatable,
};
use std::{sync::LazyLock, thread};

pub(crate) struct ProbabilityCache {
    pub(crate) errors: [f64; 255],
    matches: Vec<f64>,
}

fn pow10(x: f64) -> f64 {
    10.0_f64.powf(x)
}

// Use GKL's pow/log10 rather than the JDK functions from the Java path.
// Gaps are nonnegative signed bytes. Read qualities are indexed as unsigned.
pub(crate) static PROBABILITIES: LazyLock<ProbabilityCache> = LazyLock::new(|| {
    let errors = std::array::from_fn(|i| pow10(i as f64 / -10.0));
    let mut matches = Vec::with_capacity(128 * 129 / 2);
    for i in 0..128 {
        for j in 0..=i {
            matches.push(pow10(matchToMatchLog10(i, j, pow10, f64::log10)));
        }
    }
    ProbabilityCache { errors, matches }
});

fn invalid() -> Failure {
    exception(
        "java.lang.IllegalArgumentException",
        "Ran into invalid argument issue",
    )
}

impl ProbabilityCache {
    pub(crate) fn initializeProbabilities(
        &self,
        read: Read<'_>,
        dest: &mut [Transitions],
    ) -> HtsResult<()> {
        for (i, t) in dest.iter_mut().enumerate() {
            let ins = read.insertionGOP[i] as usize;
            let del = read.deletionGOP[i] as usize;
            let gcp = read.overallGCP[i] as usize;
            let high = ins.max(del);
            if high > 127 || gcp > 127 || read.quals[i] == 255 {
                return Err(invalid());
            }
            let gap = self.errors[gcp];
            *t = Transitions {
                matchToMatch: self.matches[high * (high + 1) / 2 + ins.min(del)],
                indelToMatch: 1.0 - gap,
                matchToInsertion: self.errors[ins],
                insertionToInsertion: gap,
                matchToDeletion: self.errors[del],
                deletionToDeletion: gap,
            };
        }
        Ok(())
    }
}

fn selectWidth(level: AVXLevel) -> HtsResult<usize> {
    #[cfg(any(target_arch = "x86", target_arch = "x86_64"))]
    let (avx2, avx512) = (
        std::is_x86_feature_detected!("avx2") && std::is_x86_feature_detected!("sse4.1"),
        !cfg!(target_vendor = "apple")
            && std::is_x86_feature_detected!("avx512f")
            && std::is_x86_feature_detected!("avx512dq")
            && std::is_x86_feature_detected!("avx512bw")
            && std::is_x86_feature_detected!("avx512vl"),
    );
    #[cfg(not(any(target_arch = "x86", target_arch = "x86_64")))]
    let (avx2, avx512) = (false, false);
    match level {
        AVXLevel::FASTEST_AVAILABLE | AVXLevel::AVX512 if avx512 => Ok(8),
        AVXLevel::FASTEST_AVAILABLE | AVXLevel::AVX2 if avx2 => Ok(4),
        AVXLevel::FASTEST_AVAILABLE | AVXLevel::SCALAR => Ok(1),
        _ => Err(exception(
            "java.lang.IllegalStateException",
            "Requested AVX level is not available on this system.",
        )),
    }
}

pub struct VectorLoglessPairPDHMM {
    width: usize,
    maxMemoryInMB: usize,
    threads: usize,
    workers: Vec<LoglessPDPairHMM>,
    mLogLikelihoodArray: Option<Vec<f64>>,
}

impl VectorLoglessPairPDHMM {
    /// The memory limit is the effective limit in MiB for the native batch.
    pub fn new(args: PDPairHMMNativeArgumentCollection) -> HtsResult<Self> {
        if args.memoryLimit <= 0 {
            return Err(exception(
                "java.lang.IllegalArgumentException",
                "maxMemoryInMB must be a positive integer.",
            ));
        }
        let width = selectWidth(args.avxLevel)?;
        let threads = match args.openMP {
            OpenMPSetting::DISABLE => 1,
            _ => (args.pairHmmNativeThreads.max(1) as usize)
                .min(thread::available_parallelism().map_or(1, usize::from)),
        };
        Ok(Self {
            width,
            maxMemoryInMB: args.memoryLimit as usize,
            threads,
            workers: Vec::new(),
            mLogLikelihoodArray: None,
        })
    }

    pub fn initialize(&mut self, _readMaxLength: i32, haplotypeMaxLength: i32) -> HtsResult<()> {
        // The vector implementation only validates this bound here.
        // The actual batch dimensions are taken from the imputed reads.
        if haplotypeMaxLength <= 0 {
            return Err(exception(
                "java.lang.IllegalArgumentException",
                format!("haplotypeMaxLength must be > 0 but got {haplotypeMaxLength}"),
            ));
        }
        Ok(())
    }

    pub fn getLogLikelihoodArray(&self) -> Option<&[f64]> {
        self.mLogLikelihoodArray.as_deref()
    }

    pub fn computeLog10Likelihoods(
        &mut self,
        alleles: &[Allele<'_>],
        processedReads: &[ProcessedRead<'_>],
        rangeForReadOverlapToDeterminedBases: i32,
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
        let count = count as usize;
        if count == 0
            || count / k != n
            || alleles
                .iter()
                .any(|h| h.bases.is_empty() || h.bases.len() != h.alternateBases.len())
        {
            return Err(invalid());
        }
        let r = length(findMaxReadLength(processedReads))?;
        let h = length(findMaxAlleleLength(alleles))?;
        // JavaData batches read-major pairs. Each batch has its own serial
        // tail. Even an overlap-pruned pair occupies a lane in the batch.
        let bytesPerPair = 5 * r as u64 + 2 * h as u64 + 24;
        let capacity = (self.maxMemoryInMB as u64 * 1024 * 1024 / bytesPerPair) as i32;
        if capacity <= 0 {
            return Err(invalid());
        }
        let batchSize = count.min(capacity as usize);
        let width = self.width;
        let masks: Vec<Vec<u8>> = alleles
            .iter()
            .map(|h| {
                h.bases
                    .iter()
                    .zip(h.alternateBases)
                    .map(|(&base, &pd)| matchingBases(base, pd))
                    .collect()
            })
            .collect();
        let jobs = n.min(self.threads);
        if self.workers.len() < jobs {
            self.workers.resize_with(jobs, LoglessPDPairHMM::default);
        }
        let flat = self.mLogLikelihoodArray.get_or_insert_with(Vec::new);
        flat.resize(count, 0.0);
        let compute = |first: usize,
                       worker: &mut LoglessPDPairHMM,
                       out: &mut [f64]|
         -> HtsResult<()> {
            worker.initialize(r, h)?;
            for (offset, row) in out.chunks_exact_mut(k).enumerate() {
                let read = processedReads[first + offset].read;
                for (a, (allele, value)) in alleles.iter().zip(row).enumerate() {
                    let pos = (first + offset) * k + a;
                    let local = pos % batchSize;
                    let size = batchSize.min(count - (pos - local));
                    let lanes = if local < size - size % width {
                        width
                    } else {
                        1
                    };
                    // A read's transitions do not depend on the haplotype or lane.
                    let (bases, pd) = (allele.bases, allele.alternateBases);
                    *value = match lanes {
                        8 => avx512Order(worker, bases, pd, read, a == 0, &masks[a]),
                        4 => worker.computeOrdered::<4>(bases, pd, read, a == 0, Some(&masks[a])),
                        _ => worker.computeOrdered::<1>(bases, pd, read, a == 0, Some(&masks[a])),
                    }
                    .map_err(|_| invalid())?
                    .log10Likelihood;
                }
            }
            Ok(())
        };
        if jobs == 1 {
            compute(0, &mut self.workers[0], flat)?;
        } else {
            thread::scope(|scope| -> HtsResult<()> {
                let mut pending = Vec::with_capacity(jobs - 1);
                // Distribute the larger row groups first. The caller starts
                // last and takes a short group. All slices remain read-major.
                let mut remainder = flat.as_mut_slice();
                let (caller, workers) = self.workers[..jobs].split_first_mut().unwrap();
                let mut firstRow = 0;
                for (j, worker) in workers.iter_mut().enumerate() {
                    let rows = n / jobs + usize::from(j < n % jobs);
                    let (part, rest) = remainder.split_at_mut(rows * k);
                    remainder = rest;
                    pending.push(scope.spawn(move || compute(firstRow, worker, part)));
                    firstRow += rows;
                }
                let first = compute(firstRow, caller, remainder);
                for job in pending {
                    job.join().unwrap()?;
                }
                first
            })?;
        }

        // As in Java, apply the alignment mask only after completing all pairs.
        let mut matrix: Vec<Vec<f64>> = (0..k).map(|_| Vec::with_capacity(n)).collect();
        for (input, row) in processedReads.iter().zip(flat.chunks_exact_mut(k)) {
            for (a, value) in row.iter_mut().enumerate() {
                if rangeForReadOverlapToDeterminedBases >= 0
                    && !alleles[a]
                        .maximumExtentOfSiteDeterminedAlleles
                        .overlapsWithMargin(
                            input.originalSpan.map(|span| span as &dyn Locatable),
                            rangeForReadOverlapToDeterminedBases.wrapping_add(1),
                        )
                        .map_err(|e| exception(e.class, e.message))?
                {
                    *value = f64::NEG_INFINITY;
                }
                matrix[a].push(*value);
            }
        }
        Ok(matrix)
    }
}

// Generic x86-64 builds can lower every f64::mul_add to a library call.
// Select hardware contraction once per pair, keeping identical rounding on
// CPUs without the instruction. The rest of the binary stays portable.
fn avx512Order(
    worker: &mut LoglessPDPairHMM,
    bases: &[u8],
    pd: &[u8],
    read: Read<'_>,
    recache: bool,
    masks: &[u8],
) -> HtsResult<crate::logless_pd_pairhmm::Likelihood> {
    #[cfg(any(target_arch = "x86", target_arch = "x86_64"))]
    if std::is_x86_feature_detected!("fma") {
        #[target_feature(enable = "fma")]
        fn hardware(
            worker: &mut LoglessPDPairHMM,
            bases: &[u8],
            pd: &[u8],
            read: Read<'_>,
            recache: bool,
            masks: &[u8],
        ) -> HtsResult<crate::logless_pd_pairhmm::Likelihood> {
            worker.computeOrdered::<8>(bases, pd, read, recache, Some(masks))
        }
        // SAFETY: fma is the only additional target feature of hardware(),
        // and has been checked on this CPU immediately above.
        return unsafe { hardware(worker, bases, pd, read, recache, masks) };
    }
    worker.computeOrdered::<8>(bases, pd, read, recache, Some(masks))
}
