//! GATK genotyping models may use additional local repeat context.
#![allow(non_snake_case)]
use crate::allele_list::AlleleRef;
use crate::{
    failure::HtsResult, genotyping_data::GenotypingData,
    genotyping_likelihoods::GenotypingLikelihoods,
};
#[cfg(feature = "htsjdk-jni")]
use jni::JNIEnv;

pub trait GenotypingModel {
    type DragstrReferenceAnalyzer: ?Sized;
    fn calculateLikelihoods<'a>(
        &self,
        #[cfg(feature = "htsjdk-jni")] env: &mut JNIEnv,
        genotypingAlleles: &'a [AlleleRef],
        data: &GenotypingData<'a>,
        paddedReference: &[u8],
        offsetForRefIntoEvent: i32,
        dragstrs: Option<&Self::DragstrReferenceAnalyzer>,
    ) -> HtsResult<GenotypingLikelihoods<'a>>;
}
