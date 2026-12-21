//! Flow likelihoods for aligned reads. Each score uses the pinned JDK and Commons Math.
#![allow(non_snake_case)]
use crate::{
    allele_likelihoods::SampleEvidenceLikelihoods,
    flow_based_alignment_argument_collection::FlowBasedAlignmentArgumentCollection,
    flow_based_haplotype::FlowBasedHaplotype,
    flow_based_read::{Direction, FlowBasedRead},
    flow_based_read_utils::ReadGroupCache,
    gatk_exception::GATKException,
    haplotype::Haplotype,
    instance_method::invoke,
    java_stack_trace::{AtJavaSite, Site},
    logging_utils,
    math_utils::Log10Methods,
    natural_log_utils::unary,
    read_likelihood_calculation_engine::filterFlowEvidence,
    read_utils::{getReadIndexForReferenceCoordinateInCigar, READ_INDEX_NOT_FOUND},
    reference_types::{Failure, HtsResult},
};
use jni::{
    objects::{GlobalRef, JByteArray, JObject},
    JNIEnv, JavaVM,
};
use std::{
    sync::{mpsc, Arc},
    thread::{self, JoinHandle},
};

const OWNER: &str =
    "org.broadinstitute.hellbender.tools.walkers.haplotypecaller.FlowBasedAlignmentLikelihoodEngine";
const FILE: &str = "FlowBasedAlignmentLikelihoodEngine.java";
pub const MAX_ERRORS_FOR_READ_CAP: f64 = 3.0;
pub const MAX_CATASTROPHIC_ERRORS_FOR_READ_CAP: f64 = 2.0;
pub const COMMON_PROB_VALUE_1: f64 = 0.988;
pub const COMMON_PROB_VALUE_2: f64 = 0.001;
const ALIGNMENT_UNCERTAINTY: i32 = 4;
fn site(line: i32) -> Site {
    Site::new(OWNER, "computeReadLikelihoods", FILE, line)
}
fn unreachableState(message: &str) -> Failure {
    GATKException::ShouldNeverReachHereException(Some(message.to_owned())).into_failure()
}
fn max(env: &mut JNIEnv, a: f64, b: f64) -> HtsResult<f64> {
    Ok(env
        .call_static_method("java/lang/Math", "max", "(DD)D", &[a.into(), b.into()])?
        .d()?)
}

pub struct FlowBasedAlignmentLikelihoodEngine {
    scoring: Arc<Scoring>,
    threadPool: Option<Vec<Worker>>,
    log10globalReadMismappingRate: f64,
    expectedErrorRatePerBase: f64,
    dynamicReadDisqualification: bool,
    readDisqualificationScale: f64,
    groups: ReadGroupCache,
}

// Only immutable scoring options and global JVM references cross threads.
// The read-group cache and the writer stay on the traversal thread.
struct Scoring {
    fbargs: FlowBasedAlignmentArgumentCollection,
    commonLog10: [f64; 2],
    precision: std::sync::OnceLock<Precision>,
    logger: GlobalRef,
}

impl FlowBasedAlignmentLikelihoodEngine {
    pub fn new(
        env: &mut JNIEnv,
        fbargs: &FlowBasedAlignmentArgumentCollection,
        log10globalReadMismappingRate: f64,
        expectedErrorRatePerBase: f64,
        dynamicReadDisqualification: bool,
        readDisqualificationScale: f64,
    ) -> HtsResult<Self> {
        env.with_local_frame(12, |env| {
            let commonLog10 = [
                unary(env, "log10", COMMON_PROB_VALUE_1)?,
                unary(env, "log10", COMMON_PROB_VALUE_2)?,
            ];
            let logger = logging_utils::getLogger(env, OWNER)?;
            if fbargs.flowLikelihoodParallelThreads > 0x7fff {
                // Keep the JDK constructor's validation before the first sample is processed.
                env.new_object(
                    "java/util/concurrent/ForkJoinPool",
                    "(I)V",
                    &[fbargs.flowLikelihoodParallelThreads.into()],
                )
                .at_pending(env, Site::new(OWNER, "<init>", FILE, 70))?;
            }
            Ok(Self {
                scoring: Arc::new(Scoring {
                    fbargs: fbargs.clone(),
                    commonLog10,
                    precision: std::sync::OnceLock::new(),
                    logger: env.new_global_ref(logger)?,
                }),
                threadPool: None,
                log10globalReadMismappingRate,
                expectedErrorRatePerBase,
                dynamicReadDisqualification,
                readDisqualificationScale,
                groups: ReadGroupCache::default(),
            })
        })
    }

    // Opt in only for the stand-alone walker, which repeatedly sends 50 reads
    // to the same engine. Grow lazily to match the existing column partition.
    pub(crate) fn withReadBatchWorkers(mut self) -> Self {
        if self.scoring.fbargs.flowLikelihoodParallelThreads > 0 {
            self.threadPool = Some(Vec::new());
        }
        self
    }

    pub fn getLog10globalReadMismappingRate(&self) -> f64 {
        self.log10globalReadMismappingRate
    }
    pub fn getExpectedErrorRatePerBase(&self) -> f64 {
        self.expectedErrorRatePerBase
    }
    pub fn isSymmetricallyNormalizeAllelesToReference(&self) -> bool {
        true
    }
    pub fn close(self) {}

    pub fn computeReadLikelihoods(
        &mut self,
        env: &mut JNIEnv,
        haplotypes: &[&Haplotype],
        hdr: &JObject,
        perSampleReadList: &[Vec<GlobalRef>],
        filterPoorly: bool,
        normalizeLikelihoods: bool,
    ) -> HtsResult<Vec<SampleEvidenceLikelihoods>> {
        let reference = haplotypes.iter().position(|h| h.isReference());
        let mut results = Vec::with_capacity(perSampleReadList.len());
        for reads in perSampleReadList {
            let raw = self
                .computeSample(env, haplotypes, hdr, reads)
                .at(env, site(112));
            let raw = if normalizeLikelihoods {
                raw.at(env, site(85))?
            } else {
                raw?
            };
            results.push(SampleEvidenceLikelihoods::new(raw, reads.len(), reference)?);
        }
        if normalizeLikelihoods {
            for result in &mut results {
                result.normalizeLikelihoods(self.log10globalReadMismappingRate, true)?;
            }
        }
        if filterPoorly {
            let threshold = self.log10MinTrueLikelihood(
                env,
                self.expectedErrorRatePerBase,
                !self.dynamicReadDisqualification,
            )?;
            filterFlowEvidence(
                env,
                &mut results,
                perSampleReadList,
                self.dynamicReadDisqualification,
                self.readDisqualificationScale,
                threshold,
            )?;
        }
        Ok(results)
    }

    pub fn log10MinTrueLikelihood(
        &self,
        env: &mut JNIEnv,
        expectedErrorRate: f64,
        capLikelihoods: bool,
    ) -> HtsResult<impl Fn(&mut JNIEnv, i32) -> HtsResult<f64>> {
        let log10ErrorRate = unary(env, "log10", expectedErrorRate)?;
        let largeEventErrorRate = max(env, self.scoring.fbargs.fillingValue, 0.000001)?;
        let log10catastrophicErrorRate = unary(env, "log10", largeEventErrorRate)?;
        Ok(move |env: &mut JNIEnv, length: i32| {
            let mut n = unary(env, "ceil", length as f64 * expectedErrorRate)?;
            if capLikelihoods {
                n = max(env, MAX_ERRORS_FOR_READ_CAP, n)?;
            }
            let mut k = unary(env, "ceil", length as f64 * largeEventErrorRate)?;
            if capLikelihoods {
                k = max(env, MAX_CATASTROPHIC_ERRORS_FOR_READ_CAP, k)?;
            }
            Ok(n * log10ErrorRate + k * log10catastrophicErrorRate)
        })
    }

    fn computeSample(
        &mut self,
        env: &mut JNIEnv,
        haplotypes: &[&Haplotype],
        hdr: &JObject,
        reads: &[GlobalRef],
    ) -> HtsResult<Vec<Vec<f64>>> {
        let (order, max_class) =
            self.groups
                .sampleFlowOrder(env, hdr, reads, &self.scoring.fbargs, site, 160)?;
        let mut processedReads = Vec::with_capacity(reads.len());
        for rd in reads {
            let mut read =
                FlowBasedRead::fromRead(env, rd.as_obj(), &order, max_class, &self.scoring.fbargs)
                    .at(env, site(170))?;
            read.applyAlignment(env)
                .map_err(|e| e.at_runtime(&[site(171)]))?;
            processedReads.push(read);
        }
        let processedHaplotypes = haplotypes
            .iter()
            .map(|h| {
                FlowBasedHaplotype::new(env, h, &order).map_err(|e| e.at_runtime(&[site(177)]))
            })
            .collect::<HtsResult<Vec<_>>>()?;
        if self.scoring.fbargs.trimToHaplotype {
            let first = processedHaplotypes.first().ok_or_else(|| {
                Failure(
                    3,
                    "java.lang.IndexOutOfBoundsException: Index 0 out of bounds for length 0"
                        .into(),
                )
            })?;
            let (start, end) = (first.getStart()?, first.getEnd()?);
            for read in &mut processedReads {
                let left = start.wrapping_sub(read.getTrimmedStart(env)?);
                let right = read.getTrimmedEnd(env)?.wrapping_sub(end);
                read.applyBaseClipping(env, left.max(0), right.max(0), true)
                    .map_err(|e| e.at_runtime(&[site(193)]))?;
            }
        }
        let mut result = vec![vec![0.0; processedReads.len()]; processedHaplotypes.len()];
        let n = (self.scoring.fbargs.flowLikelihoodParallelThreads.max(0) as usize)
            .min(processedReads.len());
        if n == 0 {
            let rows = result.iter_mut().map(Vec::as_mut_slice).collect();
            self.scoring
                .scoreColumns(env, &processedHaplotypes, &processedReads, rows)?;
        } else {
            // All flows of one read stay on the same thread. No parallel reduction
            // or FP reassociation. Workers own disjoint ranges of read columns.
            let width = processedReads.len().div_ceil(n);
            if let Some(workers) = &mut self.threadPool {
                let batch = Batch {
                    haplotypes: processedHaplotypes,
                    reads: processedReads,
                };
                batch.score(env, &self.scoring, workers, width, &mut result)?;
                return Ok(result);
            }
            let mut chunks: Vec<_> = result.iter_mut().map(|row| row.chunks_mut(width)).collect();
            let vm = env.get_java_vm()?;
            let haplotypes = &processedHaplotypes;
            let engine = &self.scoring;
            std::thread::scope(|scope| -> HtsResult<()> {
                let mut workers = Vec::with_capacity(n);
                let vm = &vm;
                for reads in processedReads.chunks(width) {
                    let rows = chunks.iter_mut().filter_map(Iterator::next).collect();
                    workers.push(scope.spawn(move || -> HtsResult<()> {
                        let mut env = vm.attach_current_thread()?;
                        engine.scoreColumns(&mut env, haplotypes, reads, rows)
                    }));
                }
                for worker in workers {
                    worker.join().map_err(|_| {
                        Failure(
                            3,
                            "java.lang.RuntimeException: flow alignment worker failed".into(),
                        )
                    })??;
                }
                Ok(())
            })?;
        }
        Ok(result)
    }

    pub fn haplotypeReadMatching(
        &self,
        env: &mut JNIEnv,
        haplotype: &FlowBasedHaplotype,
        read: &FlowBasedRead,
    ) -> HtsResult<f64> {
        let math = Log10Methods::bind(env)?;
        self.scoring.matchRead(env, &math, haplotype, read, false)
    }
    pub fn haplotypeReadMatchingExactLength(
        &self,
        env: &mut JNIEnv,
        haplotype: &FlowBasedHaplotype,
        read: &FlowBasedRead,
    ) -> HtsResult<f64> {
        let math = Log10Methods::bind(env)?;
        self.scoring.matchRead(env, &math, haplotype, read, true)
    }
}

impl Scoring {
    fn scoreColumns(
        &self,
        env: &mut JNIEnv,
        haplotypes: &[FlowBasedHaplotype],
        reads: &[FlowBasedRead],
        rows: Vec<&mut [f64]>,
    ) -> HtsResult<()> {
        let math = Log10Methods::bind(env)?;
        self.scoreBoundColumns(env, &math, haplotypes, reads, rows)
    }

    fn scoreBoundColumns<'a>(
        &self,
        env: &mut JNIEnv,
        math: &Log10Methods,
        haplotypes: &[FlowBasedHaplotype],
        reads: &[FlowBasedRead],
        rows: impl IntoIterator<Item = &'a mut [f64]>,
    ) -> HtsResult<()> {
        for (hap, row) in haplotypes.iter().zip(rows) {
            for (read, slot) in reads.iter().zip(row) {
                *slot = self.matchRead(env, math, hap, read, self.fbargs.exactMatching)?;
            }
        }
        Ok(())
    }

    fn matchRead(
        &self,
        env: &mut JNIEnv,
        math: &Log10Methods,
        haplotype: &FlowBasedHaplotype,
        read: &FlowBasedRead,
        exact: bool,
    ) -> HtsResult<f64> {
        if read.getDirection() != Direction::REFERENCE {
            return Err(unreachableState(
                "Read should be aligned with the reference",
            ));
        }
        if !read.isBaseClipped() && self.fbargs.trimToHaplotype {
            return Err(unreachableState("Reads should be trimmed to the haplotype"));
        }
        if !read.isValid() {
            return Ok(f64::NEG_INFINITY);
        }
        let originalLength = haplotype.getKeyLength();
        let (left, right) = if exact {
            (0, originalLength)
        } else {
            let start = haplotype.getStart()?;
            let cigar = haplotype.getCigar().ok_or_else(|| {
                Failure(
                    3,
                    "java.lang.NullPointerException: haplotype cigar is null".into(),
                )
            })?;
            let index = |pos| {
                getReadIndexForReferenceCoordinateInCigar(start, cigar, pos)
                    .map_or(READ_INDEX_NOT_FOUND, |v| v.0)
            };
            let haplotypeStart = index(read.getTrimmedStart(env)?);
            let haplotypeEnd = index(read.getTrimmedEnd(env)?);
            let haplotypeLength = haplotypeEnd.wrapping_sub(haplotypeStart);
            let bases = invoke!(env, read.asSAMRecord(), "getReadBases", "()[B", &[])?.l()?;
            let bases = env.auto_local(JByteArray::from(bases));
            let readLength = if bases.is_null() {
                0
            } else {
                env.get_array_length(&*bases)?
            };
            let uncertainty = readLength.wrapping_sub(haplotypeLength).max(0);
            let len = invoke!(env, haplotype.asAllele(), "length", "()I", &[])?.i()?;
            let leftClip = haplotypeStart.wrapping_sub(uncertainty).max(0);
            let rightClip = len
                .wrapping_sub(haplotypeEnd)
                .wrapping_sub(1)
                .wrapping_sub(uncertainty)
                .max(0);
            if leftClip >= len || rightClip >= len {
                return Ok(f64::NEG_INFINITY);
            }
            let [clipLeft, leftHmerClip] = haplotype.findLeftClipping(leftClip)?;
            let [clipRight, rightHmerClip] = haplotype.findRightClipping(rightClip)?;
            if clipLeft >= originalLength || clipRight >= originalLength {
                return Ok(f64::NEG_INFINITY);
            }
            if leftHmerClip < 0 || rightHmerClip < 0 {
                return Err(unreachableState("Negative hmer clips found. Check"));
            }
            (
                (clipLeft - ALIGNMENT_UNCERTAINTY).max(0),
                (originalLength - clipRight)
                    .wrapping_add(ALIGNMENT_UNCERTAINTY)
                    .min(originalLength),
            )
        };
        if self.fbargs.flowLikelihoodOptimizedComp {
            self.optimizedFlowLikelihoodScore(env, math, haplotype, read, left, right)
        } else {
            self.flowLikelihoodScore(env, math, haplotype, read, left, right)
        }
    }

    fn flowLikelihoodScore(
        &self,
        env: &mut JNIEnv,
        math: &Log10Methods,
        h: &FlowBasedHaplotype,
        r: &FlowBasedRead,
        l: i32,
        u: i32,
    ) -> HtsResult<f64> {
        if l > u {
            return Err(Failure(
                3,
                format!("java.lang.IllegalArgumentException: {l} > {u}"),
            ));
        }
        self.score::<false>(env, math, h, r, l, u)
    }
    fn optimizedFlowLikelihoodScore(
        &self,
        env: &mut JNIEnv,
        math: &Log10Methods,
        h: &FlowBasedHaplotype,
        r: &FlowBasedRead,
        l: i32,
        u: i32,
    ) -> HtsResult<f64> {
        self.score::<true>(env, math, h, r, l, u)
    }

    fn score<const OPT: bool>(
        &self,
        env: &mut JNIEnv,
        math: &Log10Methods,
        h: &FlowBasedHaplotype,
        r: &FlowBasedRead,
        l: i32,
        u: i32,
    ) -> HtsResult<f64> {
        let len = u - l;
        let mut start = 0;
        if OPT || len > 0 {
            let first = *r.getFlowOrderArray().first().ok_or_else(|| {
                Failure(
                    3,
                    "java.lang.ArrayIndexOutOfBoundsException: Index 0 out of bounds for length 0"
                        .into(),
                )
            })?;
            if len > 0 {
                start = h.getFlowOrderArray()[l as usize..u as usize]
                    .iter()
                    .position(|&base| base == first)
                    .unwrap_or(0) as i32;
            }
        }
        let n = r.getKeyLength();
        let max = r.getMaxHmer().wrapping_add(1);
        let mut best = f64::NEG_INFINITY;
        let logger = self.logger.as_obj();
        let debug = invoke!(env, logger, "isDebugEnabled", "()Z", &[])?.z()?;
        while start <= len - n {
            let mut score = 0.0;
            let from = (start + l) as usize;
            for (i, &count) in h.getKey()[from..from + n as usize].iter().enumerate() {
                let location = (count & 0xff).min(max);
                let p = r.getProb(i as i32, location)?;
                let value = if OPT && self.precisionEquals(env, p, COMMON_PROB_VALUE_1)? {
                    self.commonLog10[0]
                } else if OPT && self.precisionEquals(env, p, COMMON_PROB_VALUE_2)? {
                    self.commonLog10[1]
                } else {
                    math.log10(env, p)?
                };
                score += value;
                if debug {
                    env.with_local_frame(8, |env| -> HtsResult<()> {
                        let name =
                            crate::reference_types::text(env, r.asSAMRecord(), "getReadName")?;
                        let prob = env
                            .call_static_method(
                                "java/lang/Double",
                                "toString",
                                "(D)Ljava/lang/String;",
                                &[p.into()],
                            )?
                            .l()?;
                        let prob: String =
                            env.get_string(&jni::objects::JString::from(prob))?.into();
                        let msg = env.new_string(format!("prob:{name} {i} {location} {prob}"))?;
                        invoke!(
                            env,
                            logger,
                            "debug",
                            "(Ljava/lang/String;)V",
                            &[(&msg).into()]
                        )?;
                        Ok(())
                    })?;
                }
                if OPT && score < best {
                    break;
                }
            }
            if score > best {
                best = score;
            }
            start += ALIGNMENT_UNCERTAINTY;
        }
        Ok(best)
    }

    // Resolve Commons Math on first use. Parallel workers share only the pinned
    // class and method ID, with a thread-local JNIEnv for every invocation.
    fn precisionEquals(&self, env: &mut JNIEnv, p: f64, expected: f64) -> HtsResult<bool> {
        use jni::{
            objects::JClass,
            signature::{Primitive, ReturnType},
            sys::jvalue,
        };
        let precision = if let Some(binding) = self.precision.get() {
            binding
        } else {
            let class = env.find_class("org/apache/commons/math3/util/Precision")?;
            let class = env.auto_local(class);
            let equals = env.get_static_method_id(&*class, "equals", "(DD)Z")?;
            let owner = env.new_global_ref(&*class)?;
            self.precision.get_or_init(|| Precision { owner, equals })
        };
        let class: &JClass = precision.owner.as_obj().into();
        // SAFETY: the retained class owns this static equals(DD)Z method.
        // The argument array and return type exactly match that descriptor.
        Ok(unsafe {
            env.call_static_method_unchecked(
                class,
                precision.equals,
                ReturnType::Primitive(Primitive::Boolean),
                &[jvalue { d: p }, jvalue { d: expected }],
            )?
            .z()?
        })
    }
}

struct Precision {
    owner: GlobalRef,
    equals: jni::objects::JStaticMethodID,
}

// A batch owns its converted records until the last worker finishes. No borrowed
// slices or local JNI references outlive the thread on which they were created.
struct Batch {
    haplotypes: Vec<FlowBasedHaplotype>,
    reads: Vec<FlowBasedRead>,
}

struct Job {
    batch: Arc<Batch>,
    columns: std::ops::Range<usize>,
    values: Vec<f64>,
    completed: mpsc::Sender<(usize, HtsResult<Vec<f64>>)>,
}

struct Worker {
    requests: mpsc::Sender<Option<Job>>,
    handle: Option<JoinHandle<()>>,
    values: Vec<f64>,
}

fn workerFailure() -> Failure {
    Failure(
        3,
        "java.lang.RuntimeException: flow alignment worker failed".into(),
    )
}

impl Batch {
    fn score(
        self,
        env: &mut JNIEnv,
        scoring: &Arc<Scoring>,
        workers: &mut Vec<Worker>,
        width: usize,
        result: &mut [Vec<f64>],
    ) -> HtsResult<()> {
        let batch = Arc::new(self);
        let count = batch.reads.len();
        let jobs = count.div_ceil(width);
        while workers.len() < jobs {
            workers.push(Worker::start(env.get_java_vm()?, Arc::clone(scoring))?);
        }
        let (completed, responses) = mpsc::channel();
        for (index, worker) in workers[..jobs].iter_mut().enumerate() {
            let first = index * width;
            let columns = first..(first + width).min(count);
            let job = Job {
                batch: Arc::clone(&batch),
                columns,
                values: std::mem::take(&mut worker.values),
                completed: completed.clone(),
            };
            worker
                .requests
                .send(Some(job))
                .map_err(|_| workerFailure())?;
        }
        drop(completed);
        // Finishing order cannot reorder the output or select a later failed
        // column over an earlier one. Copy the original f64 bits without a sum.
        let mut firstError: Option<(usize, Failure)> = None;
        for _ in 0..jobs {
            let (first, response) = responses.recv().map_err(|_| workerFailure())?;
            match response {
                Ok(values) => {
                    let end = (first + width).min(count);
                    for (row, source) in result.iter_mut().zip(values.chunks_exact(end - first)) {
                        row[first..end].copy_from_slice(source);
                    }
                    workers[first / width].values = values;
                }
                Err(error) if firstError.as_ref().is_none_or(|(i, _)| first < *i) => {
                    firstError = Some((first, error));
                }
                Err(_) => {}
            }
        }
        firstError.map_or(Ok(()), |(_, error)| Err(error))
    }
}

impl Worker {
    fn start(vm: JavaVM, scoring: Arc<Scoring>) -> HtsResult<Self> {
        let (requests, queue) = mpsc::channel::<Option<Job>>();
        let handle = thread::Builder::new()
            .name("gatk-flow-align".into())
            .spawn(move || {
                // Attach once per worker and retain only the Math binding across jobs.
                let fail_start = |error: Failure| {
                    if let Ok(Some(job)) = queue.recv() {
                        let _ = job.completed.send((job.columns.start, Err(error)));
                    }
                };
                let mut env = match vm.attach_current_thread() {
                    Ok(env) => env,
                    Err(error) => return fail_start(error.into()),
                };
                let math = match Log10Methods::bind(&mut env) {
                    Ok(math) => math,
                    Err(error) => return fail_start(error.into()),
                };
                while let Ok(Some(job)) = queue.recv() {
                    let Job {
                        batch,
                        columns,
                        mut values,
                        completed,
                    } = job;
                    let first = columns.start;
                    let reads = &batch.reads[columns];
                    values.resize(batch.haplotypes.len() * reads.len(), 0.0);
                    let status = env.with_local_frame(32, |env| {
                        scoring.scoreBoundColumns(
                            env,
                            &math,
                            &batch.haplotypes,
                            reads,
                            values.chunks_mut(reads.len()),
                        )
                    });
                    drop(batch);
                    let failed = status.is_err();
                    if completed.send((first, status.map(|()| values))).is_err() || failed {
                        break;
                    }
                }
            })
            .map_err(|_| workerFailure())?;
        Ok(Self {
            requests,
            handle: Some(handle),
            values: Vec::new(),
        })
    }
}

impl Drop for Worker {
    fn drop(&mut self) {
        // The launcher destroys its JVM after the engine leaves scope, including
        // error paths. Wait for the attachment guard to detach before then.
        let _ = self.requests.send(None);
        if let Some(handle) = self.handle.take() {
            let _ = handle.join();
        }
    }
}
