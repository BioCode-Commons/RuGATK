//! Mutect2 genome-wide somatic VCF writer using TLOD bands.
#![allow(non_snake_case)]
use crate::{
    gvcf_block::boxed,
    gvcf_writer::{BlockWriter, GVCFWriter},
    homo_sapiens_constants::DEFAULT_PLOIDY,
    reference_types::HtsResult,
    somatic_gvcf_block_combiner::SomaticGVCFBlockCombiner,
    tlod_block::{scale, TLODBlock},
};
use jni::{objects::JObject, JNIEnv};

pub type SomaticGVCFWriter = BlockWriter<TLODBlock>;

impl SomaticGVCFWriter {
    pub fn new(env: &mut JNIEnv, writer: &JObject, partitions: &JObject) -> HtsResult<Self> {
        Self::construct(env, writer, partitions, None)
    }
    pub fn withPrecision(
        env: &mut JNIEnv,
        writer: &JObject,
        partitions: &JObject,
        precision: i32,
    ) -> HtsResult<Self> {
        Self::construct(env, writer, partitions, Some(precision))
    }
    fn construct(
        env: &mut JNIEnv,
        writer: &JObject,
        partitions: &JObject,
        precision: Option<i32>,
    ) -> HtsResult<Self> {
        env.with_local_frame(32,|env|{
            let a=boxed(env,1)?;
            let b=boxed(env,10)?;
            let c=boxed(env,20)?;
            let defaults=env.call_static_method("org/broadinstitute/hellbender/relocated/com/google/common/collect/ImmutableList","of","(Ljava/lang/Object;Ljava/lang/Object;Ljava/lang/Object;)Lorg/broadinstitute/hellbender/relocated/com/google/common/collect/ImmutableList;",&[(&a).into(),(&b).into(),(&c).into()])?.l()?;
            let base=GVCFWriter::new(env,writer,&defaults,false)?;
            let combiner=match precision{
                None=>SomaticGVCFBlockCombiner::new(env,partitions,DEFAULT_PLOIDY)?,
                Some(n)=>SomaticGVCFBlockCombiner::withPrecision(env,partitions,DEFAULT_PLOIDY,n)?,
            };
            Ok(Self{underlyingWriter:base.underlyingWriter,gvcfBlockCombiner:combiner})
        })
    }
    // The writer's visible-for-testing conversion uses round, unlike block membership.
    pub fn convertLODtoInt(&self, env: &mut JNIEnv, lod: f64) -> HtsResult<i32> {
        let value = lod * scale(env, self.gvcfBlockCombiner.partitionPrecision())?;
        Ok(env
            .call_static_method("java/lang/Math", "round", "(D)J", &[value.into()])?
            .j()? as i32)
    }
}
