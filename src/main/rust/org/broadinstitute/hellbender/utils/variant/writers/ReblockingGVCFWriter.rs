//! Reblocking writer with delayed output of overlapping reference blocks.
#![allow(non_snake_case)]
use crate::{
    cached_reference::CachingIndexedFastaSequenceFile,
    gvcf_writer::CombiningWriter,
    instance_method::invoke,
    reblocking_gvcf_block_combiner::ReblockingGVCFBlockCombiner,
    reblocking_options::ReblockingOptions,
    reference_types::{text, Failure, HtsResult},
    sharding_vcf_writer::VariantContextWriter,
    simple_interval::SimpleInterval,
};
use jni::{objects::JObject, JNIEnv};

pub type ReblockingGVCFWriter<'r> =
    CombiningWriter<ReblockingGVCFBlockCombiner<'r>, Box<dyn VariantContextWriter>>;
impl<'r> ReblockingGVCFWriter<'r> {
    pub fn new(
        env: &mut JNIEnv,
        underlyingWriter: &JObject,
        gqPartitions: &JObject,
        floorBlocks: bool,
        referenceReader: &'r mut CachingIndexedFastaSequenceFile,
        reblockingOptions: ReblockingOptions,
    ) -> HtsResult<Self> {
        crate::utils::nonNull(underlyingWriter)?;
        let writer = Box::new(env.new_global_ref(underlyingWriter)?);
        Self::withWriter(
            env,
            writer,
            gqPartitions,
            floorBlocks,
            referenceReader,
            reblockingOptions,
        )
    }
    pub(crate) fn withWriter(
        env: &mut JNIEnv,
        underlyingWriter: Box<dyn VariantContextWriter>,
        gqPartitions: &JObject,
        floorBlocks: bool,
        referenceReader: &'r mut CachingIndexedFastaSequenceFile,
        reblockingOptions: ReblockingOptions,
    ) -> HtsResult<Self> {
        let _base =
            crate::gvcf_block_combiner::GVCFBlockCombiner::new(env, gqPartitions, floorBlocks)?;
        Ok(Self {
            underlyingWriter,
            gvcfBlockCombiner: ReblockingGVCFBlockCombiner::new(
                env,
                gqPartitions,
                floorBlocks,
                referenceReader,
                reblockingOptions,
            )?,
        })
    }
    pub fn getVcfOutputEnd(&self) -> HtsResult<Option<SimpleInterval>> {
        let Some(contig) = self.gvcfBlockCombiner.getCurrentContig() else {
            return Ok(None);
        };
        let pos = self.gvcfBlockCombiner.getVcfOutputEnd();
        if pos == 0 {
            return Ok(None);
        }
        SimpleInterval::new(Some(contig), pos, pos)
            .map(Some)
            .map_err(|e| Failure(3, e.to_string()))
    }
    pub fn siteOverlapsBuffer(&self, env: &mut JNIEnv, vc: &JObject) -> HtsResult<bool> {
        let c = &self.gvcfBlockCombiner;
        Ok(!c.isBufferEmpty()
            && Some(text(env, vc, "getContig")?.as_str()) == c.getCurrentContig()
            && invoke!(env, vc, "getStart", "()I", &[])?.i()? <= c.getBufferEnd()
            && invoke!(env, vc, "getStart", "()I", &[])?.i()? >= c.getBufferStart())
    }
}
