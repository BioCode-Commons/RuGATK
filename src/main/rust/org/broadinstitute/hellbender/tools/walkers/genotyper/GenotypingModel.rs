//! GATK genotyping models may use additional local repeat context.
#![allow(non_snake_case)]
use crate::{
    genotyping_data::GenotypingData, genotyping_likelihoods::GenotypingLikelihoods,
    reference_types::HtsResult,
};
use jni::{objects::GlobalRef, JNIEnv};

pub trait GenotypingModel {
    type DragstrReferenceAnalyzer: ?Sized;
    fn calculateLikelihoods<'a>(
        &self,
        env: &mut JNIEnv,
        genotypingAlleles: &'a [GlobalRef],
        data: &GenotypingData<'a>,
        paddedReference: &[u8],
        offsetForRefIntoEvent: i32,
        dragstrs: Option<&Self::DragstrReferenceAnalyzer>,
    ) -> HtsResult<GenotypingLikelihoods<'a>>;
}
