//! HaplotypeCaller allele-versus-inverse scoring after regional PairHMM.
#![allow(non_snake_case)]
use crate::{
    allele_filtering::{getAlleleLikelihoodMatrix, getAlleleSOR},
    allele_likelihoods::{MarginalizedLikelihoods, SampleEvidenceLikelihoods},
    assembly_result::SharedHaplotype,
    genotyping_data::{sampleError, GenotypingData},
    genotyping_model::GenotypingModel,
    haplotype_event::Event,
    homogeneous_ploidy_model::HomogeneousPloidyModel,
    independent_sample_genotypes_model::IndependentSampleGenotypesModel,
    instance_method::invoke,
    reference_types::{Failure, HtsResult},
    sample_list::SampleList,
};
use jni::{
    objects::{GlobalRef, JIntArray},
    JNIEnv,
};

/// Valid during filtering only, before realignment replaces the SAMRecords.
/// Evidence indices refer to the original per-sample read list.
pub struct Strands<'a> {
    reads: &'a [Vec<GlobalRef>],
    cache: Vec<Vec<Option<bool>>>,
}
impl<'a> Strands<'a> {
    pub fn new(reads: &'a [Vec<GlobalRef>]) -> Self {
        Self {
            reads,
            cache: reads.iter().map(|s| vec![None; s.len()]).collect(),
        }
    }
    pub(crate) fn reverse(&mut self, env: &mut JNIEnv, s: usize, id: usize) -> HtsResult<bool> {
        let slot = self
            .cache
            .get_mut(s)
            .and_then(|r| r.get_mut(id))
            .ok_or_else(|| Failure(3, "Missing SAMRecord for allele evidence".into()))?;
        if let Some(reverse) = *slot {
            return Ok(reverse);
        }
        let reverse = invoke!(
            env,
            &self.reads[s][id],
            "getReadNegativeStrandFlag",
            "()Z",
            &[]
        )?
        .z()?;
        *slot = Some(reverse);
        Ok(reverse)
    }
}

pub(crate) fn getAlleleLikelihoodVsInverse(
    env: &mut JNIEnv,
    matrix: &MarginalizedLikelihoods,
    refRow: usize,
    samples: &dyn SampleList,
    ploidy: i32,
    model: &IndependentSampleGenotypesModel<'_, '_>,
) -> HtsResult<i32> {
    let ploidyModel = HomogeneousPloidyModel::new(Some(samples), ploidy).map_err(sampleError)?;
    let data = GenotypingData::new(&ploidyModel, samples, matrix)?;
    let alleles = [
        matrix.alleles[refRow].clone(),
        matrix.alleles[1 - refRow].clone(),
    ];
    let gl = model.calculateLikelihoods(env, &alleles, &data, &[], 0, None)?;
    let mut min = None;
    for s in 0..gl.numberOfSamples() {
        let values = invoke!(env, gl.sampleLikelihoods(s)?, "getAsPLs", "()[I", &[])?.l()?;
        let values = env.auto_local(JIntArray::from(values));
        let count = env.get_array_length(&*values)?;
        if count < 3 {
            // The upstream code always indexes PL[1] and PL[2], even if haploid.
            let error = Failure(3, format!(
                "java.lang.ArrayIndexOutOfBoundsException: Index {count} out of bounds for length {count}"
            ));
            return Err(error.at_runtime(&[crate::java_stack_trace::Site::new(
                "org.broadinstitute.hellbender.tools.walkers.haplotypecaller.AlleleFilteringHC",
                "getAlleleLikelihoodVsInverse", "AlleleFilteringHC.java", 67,
            )]));
        }
        let mut pls = [0i32; 3];
        env.get_int_array_region(&*values, 0, &mut pls)?;
        let score = pls[1].wrapping_sub(pls[0]).min(pls[2].wrapping_sub(pls[0]));
        min = Some(min.map_or(score, |old: i32| old.min(score)));
    }
    min.ok_or_else(|| Failure(3, "java.util.NoSuchElementException".into()))
}

#[allow(clippy::too_many_arguments)]
pub fn scoreWithStrands(
    env: &mut JNIEnv,
    event: &Event,
    enabled: &[bool],
    supports: &[bool],
    haplotypes: &[SharedHaplotype],
    likelihoods: &[SampleEvidenceLikelihoods],
    strands: &mut Strands<'_>,
    samples: &dyn SampleList,
    ploidy: i32,
    model: &IndependentSampleGenotypesModel<'_, '_>,
) -> HtsResult<(i32, f64)> {
    let (matrix, refRow) =
        getAlleleLikelihoodMatrix(env, event, enabled, supports, haplotypes, likelihoods)?;
    let rpl = getAlleleLikelihoodVsInverse(env, &matrix, refRow, samples, ploidy, model)
        .map_err(|e| rplStreamError(e, "lambda$subsetHaplotypesByAlleles$10", 187, "subsetHaplotypesByAlleles", 187))?;
    let sor = getAlleleSOR(env, &matrix, refRow, strands)?;
    Ok((rpl, sor))
}

#[allow(clippy::too_many_arguments)]
pub fn score(
    env: &mut JNIEnv,
    event: &Event,
    enabled: &[bool],
    supports: &[bool],
    haplotypes: &[SharedHaplotype],
    likelihoods: &[SampleEvidenceLikelihoods],
    reads: &[Vec<GlobalRef>],
    samples: &dyn SampleList,
    ploidy: i32,
    model: &IndependentSampleGenotypesModel<'_, '_>,
) -> HtsResult<(i32, f64)> {
    scoreWithStrands(
        env,
        event,
        enabled,
        supports,
        haplotypes,
        likelihoods,
        &mut Strands::new(reads),
        samples,
        ploidy,
        model,
    )
}

/// Original JDK IntStream.range(...).mapToObj(...).collect(toList()).
/// The mapper and terminal operation can occur on different source lines.
pub(crate) fn rplStreamError(
    error: Failure,
    mapper: &'static str,
    mapperLine: i32,
    method: &'static str,
    collectLine: i32,
) -> Failure {
    use crate::java_stack_trace::Site;
    const FILTER: &str = "org.broadinstitute.hellbender.tools.walkers.haplotypecaller.AlleleFiltering";
    error.at_runtime(&[
        Site::new(FILTER, mapper, "AlleleFiltering.java", mapperLine),
        Site::java_base("java.util.stream.IntPipeline$1$1", "accept", "IntPipeline.java", 180),
        Site::java_base("java.util.stream.Streams$RangeIntSpliterator", "forEachRemaining", "Streams.java", 104),
        Site::java_base("java.util.Spliterator$OfInt", "forEachRemaining", "Spliterator.java", 711),
        Site::java_base("java.util.stream.AbstractPipeline", "copyInto", "AbstractPipeline.java", 509),
        Site::java_base("java.util.stream.AbstractPipeline", "wrapAndCopyInto", "AbstractPipeline.java", 499),
        Site::java_base("java.util.stream.ReduceOps$ReduceOp", "evaluateSequential", "ReduceOps.java", 921),
        Site::java_base("java.util.stream.AbstractPipeline", "evaluate", "AbstractPipeline.java", 234),
        Site::java_base("java.util.stream.ReferencePipeline", "collect", "ReferencePipeline.java", 682),
        Site::new(FILTER, method, "AlleleFiltering.java", collectLine),
    ])
}
