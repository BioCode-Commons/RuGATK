//! Genotypes of different samples are conditionally independent.
#![allow(non_snake_case)]
use crate::{
    allele_likelihood_matrix_mapper::AlleleLikelihoodMatrixMapper,
    allele_list::AlleleList,
    genotype_likelihood_calculator::log10GenotypeLikelihoods,
    genotyping_data::{sampleError, GenotypingData},
    genotyping_likelihoods::GenotypingLikelihoods,
    genotyping_model::GenotypingModel,
    pairhmm::Log10Math,
    reference_types::{Failure, HtsResult},
    sample_list::SampleList,
};
use jni::{objects::GlobalRef, JNIEnv};

pub struct IndependentSampleGenotypesModel<'m, 'vm> {
    pub(crate) math: &'m Log10Math<'vm>,
}
impl<'m, 'vm> IndependentSampleGenotypesModel<'m, 'vm> {
    pub fn new(math: &'m Log10Math<'vm>) -> Self {
        Self { math }
    }
}
impl GenotypingModel for IndependentSampleGenotypesModel<'_, '_> {
    type DragstrReferenceAnalyzer = ();
    fn calculateLikelihoods<'a>(
        &self,
        env: &mut JNIEnv,
        genotypingAlleles: &'a [GlobalRef],
        data: &GenotypingData<'a>,
        _paddedReference: &[u8],
        _offsetForRefIntoEvent: i32,
        _dragstrs: Option<&()>,
    ) -> HtsResult<GenotypingLikelihoods<'a>> {
        let permutation = data.permutation(env, genotypingAlleles)?;
        let mapper = AlleleLikelihoodMatrixMapper::new(&permutation);
        let count = data.numberOfSamples();
        let model = data.ploidyModel();
        let mut likelihoods = Vec::with_capacity(count as usize);
        let mut rows = Vec::with_capacity(genotypingAlleles.len());
        for i in 0..count {
            let ploidy = model.samplePloidy(i).map_err(sampleError)?;
            let source = data.readLikelihoods().sampleMatrix(i as usize);
            let matrix = mapper.mapAlleles(source, &mut rows)?;
            let gl = log10GenotypeLikelihoods(ploidy as u32, matrix, self.math, env)
                .map_err(|e| Failure(3, e))?;
            let gl = env.auto_local(gl);
            likelihoods.push(env.new_global_ref(&*gl)?);
        }
        GenotypingLikelihoods::new(genotypingAlleles, model, likelihoods)
    }
}
