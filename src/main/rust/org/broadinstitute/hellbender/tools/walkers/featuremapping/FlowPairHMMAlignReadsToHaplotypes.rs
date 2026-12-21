//! ReadWalker that scores each read against a FASTA of candidate haplotypes.
#![allow(non_snake_case)]
use crate::{
    allele_likelihood_writer::AlleleLikelihoodWriter,
    allele_likelihoods::SampleEvidenceLikelihoods,
    assembly_result::SharedHaplotype,
    concise_allele_likelihood_writer::ConciseAlleleLikelihoodWriter,
    flow_based_alignment_argument_collection::FlowBasedAlignmentArgumentCollection,
    flow_based_alignment_likelihood_engine::FlowBasedAlignmentLikelihoodEngine,
    flow_based_hmm_engine::FlowBasedHMMEngine,
    genotyping_data::sampleError,
    haplotype::Haplotype,
    indexed_sample_list::IndexedSampleList,
    instance_method::invoke,
    java_stack_trace::{AtJavaSite, Site},
    likelihood_engine_argument_collection::LikelihoodEngineArgumentCollection,
    read_likelihood_calculation_engine::{Implementation, ReadLikelihoodCalculationEngine},
    reference_types::{Failure, HtsResult},
};
use jni::{
    objects::{GlobalRef, JByteArray, JObject},
    JNIEnv, JavaVM,
};
use std::{cell::RefCell, rc::Rc};

#[path = "FlowPairHMMAlignReadsToHaplotypes/cli.rs"]
pub mod cli;

const OWNER: &str =
    "org.broadinstitute.hellbender.tools.walkers.featuremapping.FlowPairHMMAlignReadsToHaplotypes";
const BUFFER_SIZE_LIMIT: usize = 50;

fn site(method: &'static str, line: i32) -> Site {
    Site::new(
        OWNER,
        method,
        "FlowPairHMMAlignReadsToHaplotypes.java",
        line,
    )
}

fn start(line: i32) -> Site {
    site("onTraversalStart", line)
}

/// The flow engine returns its indexed (possibly deduplicated) alleles in row order.
pub type ReadByHaplotypeMatrix = (Vec<SharedHaplotype>, SampleEvidenceLikelihoods);

enum OutputWriter {
    Expanded(AlleleLikelihoodWriter),
    Concise(ConciseAlleleLikelihoodWriter),
}

pub struct FlowPairHMMAlignReadsToHaplotypes {
    outputWriter: OutputWriter,
    haplotypeList: Vec<SharedHaplotype>,
    haplotypeToName: GlobalRef,
    readBuffer: Vec<GlobalRef>,
    writeHeader: bool,
    readCount: i32,
}

impl FlowPairHMMAlignReadsToHaplotypes {
    pub fn onTraversalStart(
        env: &mut JNIEnv,
        output: &str,
        conciseOutputFormat: bool,
        haplotypesFa: &str,
        refHaplotypeName: Option<&str>,
    ) -> HtsResult<Self> {
        Self::onTraversalStartWithPaths(
            env,
            Some(output),
            conciseOutputFormat,
            Some(haplotypesFa),
            refHaplotypeName,
        )
    }

    fn onTraversalStartWithPaths(
        env: &mut JNIEnv,
        output: Option<&str>,
        conciseOutputFormat: bool,
        haplotypesFa: Option<&str>,
        refHaplotypeName: Option<&str>,
    ) -> HtsResult<Self> {
        env.with_local_frame(32, |env| {
            // An explicit Barclay null satisfies presence checks for these two
            // scalar options. The walker opens its output before touching FASTA.
            let output = output.ok_or_else(|| {
                const UTILS: &str = "org.broadinstitute.hellbender.utils.Utils";
                const IO: &str = "org.broadinstitute.hellbender.utils.io.IOUtils";
                Failure(3, "java.lang.IllegalArgumentException: Null object is not allowed here.".into())
                    .at_runtime(&[
                        Site::new(UTILS, "nonNull", "Utils.java", 643),
                        Site::new(UTILS, "nonNull", "Utils.java", 631),
                        Site::new(IO, "getPath", "IOUtils.java", 763),
                        start(if conciseOutputFormat { 117 } else { 115 }),
                    ])
            })?;
            let path = crate::io_utils::getPath(env, output)
                .at_pending(env, start(if conciseOutputFormat { 117 } else { 115 }))?;
            let outputWriter = if conciseOutputFormat {
                OutputWriter::Concise(
                    ConciseAlleleLikelihoodWriter::new(env, &path).at_pending(env, start(117))?,
                )
            } else {
                OutputWriter::Expanded(
                    AlleleLikelihoodWriter::new(env, &path, None).at_pending(env, start(115))?,
                )
            };
            let mut haplotypeList = Vec::new();
            let haplotypesFa = haplotypesFa.ok_or_else(|| {
                Failure(3, "java.lang.NullPointerException: Cannot invoke \"org.broadinstitute.hellbender.engine.GATKPath.toPath()\" because \"this.haplotypesFa\" is null".into())
                    .at_runtime(&[start(123)])
            })?;
            let input = crate::gatk_path::parse(env, "haplotypes", haplotypesFa, None)?;
            let fasta = crate::gatk_path::toPath(env, &input).at_pending(env, start(123))?;
            let file = env
                .new_object(
                    "htsjdk/samtools/reference/FastaSequenceFile",
                    "(Ljava/nio/file/Path;Z)V",
                    &[(&fasta).into(), false.into()],
                )
                .at_pending(env, start(123))?;
            let reference = refHaplotypeName
                .map(|name| env.new_string(name))
                .transpose()?
                .map(JObject::from)
                .unwrap_or_default();
            let names = env.new_object("java/util/HashMap", "()V", &[])?;
            loop {
                let seq = invoke!(
                    env,
                    &file,
                    "nextSequence",
                    "()Lhtsjdk/samtools/reference/ReferenceSequence;",
                    &[]
                )
                .at_pending(env, start(if haplotypeList.is_empty() { 124 } else { 131 }))?
                .l()?;
                if seq.is_null() {
                    break;
                }
                let seq = env.auto_local(seq);
                env.with_local_frame(12, |env| -> HtsResult<()> {
                    let bases =
                        JByteArray::from(invoke!(env, &*seq, "getBases", "()[B", &[])?.l()?);
                    let name = invoke!(env, &*seq, "getName", "()Ljava/lang/String;", &[])?.l()?;
                    let isRef = invoke!(
                        env,
                        &name,
                        "equals",
                        "(Ljava/lang/Object;)Z",
                        &[(&reference).into()]
                    )?
                    .z()?;
                    let sequence = env.convert_byte_array(&bases)?;
                    let hap = Haplotype::new(env, &sequence, isRef).at(env, start(128))?;
                    haplotypeList.push(Rc::new(RefCell::new(hap)));
                    // The map key uses the original FASTA bytes, before allele normalization.
                    let key = env.new_object("java/lang/String", "([B)V", &[(&bases).into()])?;
                    invoke!(
                        env,
                        &names,
                        "put",
                        "(Ljava/lang/Object;Ljava/lang/Object;)Ljava/lang/Object;",
                        &[(&key).into(), (&name).into()]
                    )?;
                    Ok(())
                })?;
            }
            Ok(Self {
                outputWriter,
                haplotypeList,
                haplotypeToName: env.new_global_ref(names)?,
                readBuffer: Vec::with_capacity(BUFFER_SIZE_LIMIT),
                writeHeader: true,
                readCount: 0,
            })
        })
    }

    fn bufferRead(&mut self, read: GlobalRef) -> bool {
        self.readBuffer.push(read);
        self.readCount = self.readCount.wrapping_add(1);
        self.readBuffer.len() == BUFFER_SIZE_LIMIT
    }

    pub fn apply(
        &mut self,
        env: &mut JNIEnv,
        read: GlobalRef,
        calculate: impl FnOnce(
            &mut JNIEnv,
            &[SharedHaplotype],
            &IndexedSampleList,
            &[GlobalRef],
        ) -> HtsResult<ReadByHaplotypeMatrix>,
    ) -> HtsResult<()> {
        if self.bufferRead(read) {
            self.writeBatch(env, calculate)?;
        }
        Ok(())
    }

    pub fn onTraversalSuccess(
        &mut self,
        env: &mut JNIEnv,
        calculate: impl FnOnce(
            &mut JNIEnv,
            &[SharedHaplotype],
            &IndexedSampleList,
            &[GlobalRef],
        ) -> HtsResult<ReadByHaplotypeMatrix>,
    ) -> HtsResult<()> {
        // The original makes the final call even after a full last batch.
        self.writeBatch(env, calculate)
    }

    fn writeBatch(
        &mut self,
        env: &mut JNIEnv,
        calculate: impl FnOnce(
            &mut JNIEnv,
            &[SharedHaplotype],
            &IndexedSampleList,
            &[GlobalRef],
        ) -> HtsResult<ReadByHaplotypeMatrix>,
    ) -> HtsResult<()> {
        let sample = "sm1".encode_utf16().collect::<Vec<_>>();
        let samples =
            IndexedSampleList::fromCollection(Some(&[Some(sample.into())])).map_err(sampleError)?;
        let (alleles, matrix) = calculate(env, &self.haplotypeList, &samples, &self.readBuffer)?;
        self.writeMatrix(env, &alleles, std::slice::from_ref(&matrix))?;
        self.finishBatch();
        Ok(())
    }

    fn writeMatrix(
        &self,
        env: &mut JNIEnv,
        alleles: &[SharedHaplotype],
        likelihoods: &[SampleEvidenceLikelihoods],
    ) -> HtsResult<()> {
        let reads = std::slice::from_ref(&self.readBuffer);
        let offset = self.readCount.wrapping_sub(BUFFER_SIZE_LIMIT as i32);
        match &self.outputWriter {
            OutputWriter::Expanded(writer) => writer.writeAlleleLikelihoodsAsMatrix(
                env,
                alleles,
                reads,
                likelihoods,
                self.haplotypeToName.as_obj(),
                self.writeHeader,
                offset,
            ),
            OutputWriter::Concise(writer) => writer.writeAlleleLikelihoodsAsMatrix(
                env,
                alleles,
                reads,
                likelihoods,
                self.haplotypeToName.as_obj(),
                self.writeHeader,
                offset,
            ),
        }
    }

    fn finishBatch(&mut self) {
        self.writeHeader = false;
        self.readBuffer.clear();
    }

    // IndexedAlleleList keeps the first occurrence of each equal haplotype.
    // The writer uses this order, but the sequence-to-name map above keeps
    // the *last* name, including for duplicates. The FASTA never changes.
    fn indexHaplotypes(&mut self) {
        let keep = {
            let haps = self
                .haplotypeList
                .iter()
                .map(|h| h.borrow())
                .collect::<Vec<_>>();
            let mut seen = std::collections::HashSet::with_capacity(haps.len());
            haps.iter()
                .map(|h| seen.insert((h.getUniquenessValue(), h.isReference(), h.getBases())))
                .collect::<Vec<_>>()
        };
        self.haplotypeList.retain({
            let mut keep = keep.into_iter();
            move |_| keep.next().expect("one index per FASTA entry")
        });
    }

    fn initializeAligner<'vm>(
        env: &mut JNIEnv,
        vm: &'vm JavaVM,
        alignerName: Option<Implementation>,
        mut fbargs: FlowBasedAlignmentArgumentCollection,
        mut likelihoodArgs: LikelihoodEngineArgumentCollection,
    ) -> HtsResult<ReadLikelihoodCalculationEngine<'vm>> {
        fbargs.keepBoundaryFlows = true;
        fbargs.trimToHaplotype = false;
        fbargs.exactMatching = true;
        match alignerName {
            Some(Implementation::FlowBasedHMM) => {
                // The walker's constructor always passes null for DragstrParams.
                likelihoodArgs.dontUseDragstrPairHMMScores = true;
                FlowBasedHMMEngine::new(env, vm, &fbargs, &likelihoodArgs, 10000.0)
                    .at(env, start(135))
                    .map(Box::new)
                    .map(ReadLikelihoodCalculationEngine::FlowBasedHMM)
            }
            Some(Implementation::FlowBased) => {
                FlowBasedAlignmentLikelihoodEngine::new(env, &fbargs, 10000.0, 1.0, false, 0.0)
                    .at(env, start(142))
                    .map(FlowBasedAlignmentLikelihoodEngine::withReadBatchWorkers)
                    .map(Box::new)
                    .map(ReadLikelihoodCalculationEngine::FlowBased)
            }
            _ => Err(Failure(
                3,
                "java.lang.RuntimeException: Accepted engines are FlowBasedHMM or FlowBased".into(),
            )
            .at_runtime(&[start(146)])),
        }
    }

    fn calculateLikelihoods(
        &self,
        env: &mut JNIEnv,
        aligner: &mut ReadLikelihoodCalculationEngine,
        sequenceHeader: &JObject,
    ) -> HtsResult<Vec<SampleEvidenceLikelihoods>> {
        let haps = self
            .haplotypeList
            .iter()
            .map(|h| h.borrow())
            .collect::<Vec<_>>();
        let refs = haps.iter().map(|h| &**h).collect::<Vec<_>>();
        // The sample map has one entry ("sm1"), irrespective of read group.
        // Neither filtering nor normalization is requested by this walker.
        let reads = std::slice::from_ref(&self.readBuffer);
        match aligner {
            ReadLikelihoodCalculationEngine::FlowBasedHMM(engine) => engine
                .computeReadLikelihoods(env, &refs, sequenceHeader, reads, false, false)
                .at(env, site("calculateLikelihoods", 176)),
            ReadLikelihoodCalculationEngine::FlowBased(engine) => engine
                .computeReadLikelihoods(env, &refs, sequenceHeader, reads, false, false)
                .at(env, site("calculateLikelihoods", 178)),
            ReadLikelihoodCalculationEngine::PairHMM(_) => {
                unreachable!("rejected by onTraversalStart")
            }
        }
    }

    fn scoreBatch(
        &mut self,
        env: &mut JNIEnv,
        aligner: &mut ReadLikelihoodCalculationEngine,
        header: &JObject,
        last: bool,
    ) -> HtsResult<()> {
        let (method, line) = if last {
            ("onTraversalSuccess", 165)
        } else {
            ("apply", 156)
        };
        env.with_local_frame(128, |env| -> HtsResult<()> {
            let likelihoods = self
                .calculateLikelihoods(env, aligner, header)
                .at(env, site(method, line))?;
            self.writeMatrix(env, &self.haplotypeList, &likelihoods)
                .at(env, site(method, line + 1))
        })?;
        self.finishBatch();
        Ok(())
    }

    pub fn close(&self, env: &mut JNIEnv) -> HtsResult<()> {
        match &self.outputWriter {
            OutputWriter::Expanded(writer) => writer.close(env),
            OutputWriter::Concise(writer) => writer.close(env),
        }
    }
}
