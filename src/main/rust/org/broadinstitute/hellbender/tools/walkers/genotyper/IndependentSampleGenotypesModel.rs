//! Genotypes of different samples are conditionally independent.
use crate::{
    allele_likelihood_matrix_mapper::AlleleLikelihoodMatrixMapper,
    allele_list::AlleleList,
    failure::{Failure, HtsResult},
    genotype_likelihood_calculator::log10GenotypeLikelihoods,
    genotyping_data::{sampleError, GenotypingData},
    genotyping_likelihoods::GenotypingLikelihoods,
    genotyping_model::GenotypingModel,
    sample_list::SampleList,
};

#[derive(Default)]
pub struct IndependentSampleGenotypesModel;
impl IndependentSampleGenotypesModel {
    pub fn new() -> Self {
        Self
    }
}
impl GenotypingModel for IndependentSampleGenotypesModel {
    type DragstrReferenceAnalyzer = ();
    fn calculateLikelihoods<'a>(
        &self,
        genotypingAlleles: &'a [crate::allele_list::AlleleRef],
        data: &GenotypingData<'a>,
        _paddedReference: &[u8],
        _offsetForRefIntoEvent: i32,
        _dragstrs: Option<&()>,
    ) -> HtsResult<GenotypingLikelihoods<'a>> {
        let permutation = data.permutation(genotypingAlleles)?;
        let mapper = AlleleLikelihoodMatrixMapper::new(&permutation);
        let count = data.numberOfSamples();
        let model = data.ploidyModel();
        let mut likelihoods = Vec::with_capacity(count as usize);
        let mut rows = Vec::with_capacity(genotypingAlleles.len());
        for i in 0..count {
            let ploidy = model.samplePloidy(i).map_err(sampleError)?;
            let source = data.readLikelihoods().sampleMatrix(i as usize);
            let matrix = mapper.mapAlleles(source, &mut rows)?;
            likelihoods.push(log10GenotypeLikelihoods(ploidy, matrix).map_err(|e| Failure(3, e))?);
        }
        GenotypingLikelihoods::new(genotypingAlleles, model, likelihoods)
    }
}
