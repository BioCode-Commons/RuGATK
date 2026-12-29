//! Write single-sample somatic gVCFs using the shared native writer.
#![allow(non_snake_case)]
use crate::{
    failure::HtsResult,
    gvcf_block_combiner_native::{SomaticGVCFBlockCombiner, TLODBlock},
    gvcf_writer_native::BlockWriter,
    homo_sapiens_constants::DEFAULT_PLOIDY,
};
use ruhtsjdk::htsjdk::variant::variantcontext::writer::VariantContextWriter;

pub type SomaticGVCFWriter<W> = BlockWriter<W, TLODBlock>;

impl<W: VariantContextWriter> SomaticGVCFWriter<W> {
    pub fn new(underlyingWriter: W, lodPartitions: &[f64]) -> HtsResult<Self> {
        Ok(Self {
            underlyingWriter,
            gvcfBlockCombiner: SomaticGVCFBlockCombiner::new(lodPartitions, DEFAULT_PLOIDY)?,
        })
    }
    pub fn withPartitionPrecision(
        underlyingWriter: W,
        lodPartitions: &[f64],
        partitionPrecision: i32,
    ) -> HtsResult<Self> {
        Ok(Self {
            underlyingWriter,
            gvcfBlockCombiner: SomaticGVCFBlockCombiner::withPartitionPrecision(
                lodPartitions,
                DEFAULT_PLOIDY,
                partitionPrecision,
            )?,
        })
    }
    pub fn convertLODtoInt(&self, value: f64) -> i32 {
        // This writer helper uses Math.round(double) narrowed from long to int.
        // The combiner itself uses floor followed by a direct cast to int.
        let scaled = value * self.gvcfBlockCombiner.scale();
        let lower = scaled.floor();
        let rounded = if scaled - lower >= 0.5 {
            lower + 1.0
        } else {
            lower
        };
        rounded as i64 as i32
    }
}
