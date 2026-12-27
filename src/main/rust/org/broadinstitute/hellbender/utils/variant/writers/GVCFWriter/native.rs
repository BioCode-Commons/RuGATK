//! Single-sample GVCF writer for HC calls without posterior adjustment.
#![allow(non_snake_case)]
use crate::{
    failure::HtsResult, gvcf_block_combiner_native::GVCFBlockCombiner,
    variant_walker_base_native::writerError,
};
use ruhtsjdk::htsjdk::variant::{
    variantcontext::{writer::VariantContextWriter, VariantContext},
    vcf::VCFHeader,
};

pub struct GVCFWriter<W: VariantContextWriter> {
    underlyingWriter: W,
    gvcfBlockCombiner: GVCFBlockCombiner,
}

impl<W: VariantContextWriter> GVCFWriter<W> {
    pub fn new(underlyingWriter: W, gqPartitions: &[i32], floorBlocks: bool) -> HtsResult<Self> {
        Ok(Self {
            underlyingWriter,
            gvcfBlockCombiner: GVCFBlockCombiner::new(gqPartitions, floorBlocks)?,
        })
    }

    pub fn writeHeader(&mut self, header: &mut VCFHeader) -> HtsResult<()> {
        self.gvcfBlockCombiner.addRangesToHeader(header)?;
        self.underlyingWriter
            .writeHeader(header)
            .map_err(writerError)
    }

    pub fn setHeader(&mut self, header: &mut VCFHeader) -> HtsResult<()> {
        self.gvcfBlockCombiner.addRangesToHeader(header)?;
        self.underlyingWriter.setHeader(header).map_err(writerError)
    }

    pub fn add(&mut self, vc: VariantContext) -> HtsResult<()> {
        self.gvcfBlockCombiner.submit(vc)?;
        self.output()
    }

    fn output(&mut self) -> HtsResult<()> {
        if self.gvcfBlockCombiner.hasFinalizedItems() {
            // Remove every completed block even on an underlying write error,
            // as consumeFinalizedItems does before forEach in GATK.
            for item in self.gvcfBlockCombiner.drainFinalizedItems() {
                self.underlyingWriter.add(item).map_err(writerError)?;
            }
        }
        Ok(())
    }

    pub fn close(&mut self) -> HtsResult<()> {
        let result = self
            .gvcfBlockCombiner
            .signalEndOfInput()
            .and_then(|_| self.output());
        // The Java finally clause closes even when the final emission fails.
        // A close error takes precedence over the pending error.
        self.underlyingWriter.close().map_err(writerError)?;
        result
    }

    pub fn checkError(&self) -> bool {
        self.underlyingWriter.checkError()
    }
}

/// Scope the same compression policy over the underlying writer's creation,
/// all GVCF records, close, and the index.
#[cfg(not(feature = "htsjdk-jni"))]
pub fn withCompression<T>(useJdkDeflater: bool, write: impl FnOnce() -> T) -> T {
    crate::gkl_bgzf::with_compression(crate::gkl_bgzf::Level::Launcher, useJdkDeflater, write)
}
