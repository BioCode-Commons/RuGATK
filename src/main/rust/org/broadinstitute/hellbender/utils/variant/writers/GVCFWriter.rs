//! Write GATK hom-reference bands through the original HTSJDK writer.
#![allow(non_snake_case)]
use crate::{
    gvcf_block_combiner::{BlockCombiner, GVCFBlockCombiner, ReferenceBlock},
    reference_types::HtsResult,
    sharding_vcf_writer::VariantContextWriter,
};
use jni::{
    objects::{GlobalRef, JObject},
    JNIEnv,
};
pub const GVCF_BLOCK: &str = "GVCFBlock";
pub type GVCFWriter = BlockWriter<crate::hom_ref_block::HomRefBlock>;
pub type BlockWriter<B> = CombiningWriter<BlockCombiner<B>>;

pub trait HeaderCombiner: crate::push_pull_transformer::PushPullTransformer {
    fn addRangesToHeader(&self, env: &mut JNIEnv, header: &JObject) -> HtsResult<()>;
}
impl<B: ReferenceBlock> HeaderCombiner for BlockCombiner<B> {
    fn addRangesToHeader(&self, env: &mut JNIEnv, header: &JObject) -> HtsResult<()> {
        self.addRangesToHeader(env, header)
    }
}

pub struct CombiningWriter<C: HeaderCombiner, W = GlobalRef> {
    pub(crate) underlyingWriter: W,
    pub(crate) gvcfBlockCombiner: C,
}
impl GVCFWriter {
    pub fn new(
        env: &mut JNIEnv,
        writer: &JObject,
        partitions: &JObject,
        floorBlocks: bool,
    ) -> HtsResult<Self> {
        crate::utils::nonNull(writer)?;
        Ok(Self {
            underlyingWriter: env.new_global_ref(writer)?,
            gvcfBlockCombiner: GVCFBlockCombiner::new(env, partitions, floorBlocks)?,
        })
    }
}
impl<C: HeaderCombiner, W: VariantContextWriter> CombiningWriter<C, W> {
    pub fn writeHeader(&mut self, env: &mut JNIEnv, header: &JObject) -> HtsResult<()> {
        self.gvcfBlockCombiner.addRangesToHeader(env, header)?;
        self.underlyingWriter.writeHeader(env, header)
    }
    pub fn setHeader(&mut self, env: &mut JNIEnv, header: &JObject) -> HtsResult<()> {
        self.gvcfBlockCombiner.addRangesToHeader(env, header)?;
        self.underlyingWriter.setHeader(env, header)
    }
    pub fn close(&mut self, env: &mut JNIEnv) -> HtsResult<()> {
        let result = self
            .gvcfBlockCombiner
            .signalEndOfInput(env)
            .and_then(|_| self.output(env));
        // Java finally always runs close, whose failure overrides an earlier one.
        let pending = if result.is_err() && env.exception_check()? {
            let t = env.exception_occurred()?;
            env.exception_clear()?;
            Some(t)
        } else {
            None
        };
        self.underlyingWriter.close(env)?;
        if let Some(t) = pending {
            env.throw(t)?;
        }
        result
    }
    pub fn checkError(&self, env: &mut JNIEnv) -> HtsResult<bool> {
        self.underlyingWriter.checkError(env)
    }
    pub fn add(&mut self, env: &mut JNIEnv, vc: &JObject) -> HtsResult<()> {
        self.gvcfBlockCombiner.submit(env, vc)?;
        self.output(env)
    }
    fn output(&mut self, env: &mut JNIEnv) -> HtsResult<()> {
        if self.gvcfBlockCombiner.hasFinalizedItems() {
            for vc in self.gvcfBlockCombiner.consumeFinalizedItems() {
                self.underlyingWriter.add(env, vc.as_obj())?;
            }
        }
        Ok(())
    }
}
impl<C: HeaderCombiner, W: VariantContextWriter> VariantContextWriter for CombiningWriter<C, W> {
    fn writeHeader(&mut self, e: &mut JNIEnv, h: &JObject) -> HtsResult<()> {
        self.writeHeader(e, h)
    }
    fn setHeader(&mut self, e: &mut JNIEnv, h: &JObject) -> HtsResult<()> {
        self.setHeader(e, h)
    }
    fn add(&mut self, e: &mut JNIEnv, v: &JObject) -> HtsResult<()> {
        self.add(e, v)
    }
    fn close(&mut self, e: &mut JNIEnv) -> HtsResult<()> {
        self.close(e)
    }
    fn checkError(&self, e: &mut JNIEnv) -> HtsResult<bool> {
        self.checkError(e)
    }
}
