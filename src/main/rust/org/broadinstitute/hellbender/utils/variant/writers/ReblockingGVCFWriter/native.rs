//! ReblockingGVCFWriter borrows the same reference across trimming and emission.
#![allow(non_snake_case)]
use crate::{
    failure::HtsResult,
    reblocking_gvcf_block_combiner_native::ReblockingGVCFBlockCombiner,
    reblocking_options::ReblockingOptions,
    reference_context_native::ReferenceContext,
    variant_walker_base_native::writerError,
};
use ruhtsjdk::htsjdk::variant::{
    variantcontext::{writer::VariantContextWriter, VariantContext},
    vcf::VCFHeader,
};

pub(crate) struct ReblockingGVCFWriter<'a> {
    underlyingWriter: &'a mut dyn VariantContextWriter,
    gvcfBlockCombiner: ReblockingGVCFBlockCombiner,
}

impl<'a> ReblockingGVCFWriter<'a> {
    pub(crate) fn new(
        underlyingWriter: &'a mut dyn VariantContextWriter,
        gqPartitions: &[i32],
        floorBlocks: bool,
        options: ReblockingOptions,
    ) -> Result<Self, String> {
        Ok(Self {
            underlyingWriter,
            gvcfBlockCombiner: ReblockingGVCFBlockCombiner::new(gqPartitions, floorBlocks, options)?,
        })
    }

    pub(crate) fn writeHeader(&mut self, header: &mut VCFHeader) -> HtsResult<()> {
        self.gvcfBlockCombiner.base.addRangesToHeader(header)?;
        self.underlyingWriter.writeHeader(header).map_err(writerError)
    }

    pub(crate) fn add(
        &mut self,
        vc: VariantContext,
        reference: &mut ReferenceContext,
    ) -> HtsResult<()> {
        self.gvcfBlockCombiner.submit(vc, reference)?;
        self.output()
    }

    fn output(&mut self) -> HtsResult<()> {
        let base = &mut self.gvcfBlockCombiner.base;
        if base.hasFinalizedItems() {
            for item in base.drainFinalizedItems() {
                self.underlyingWriter.add(item).map_err(writerError)?;
            }
        }
        Ok(())
    }

    pub(crate) fn getVcfOutputEnd(&self) -> Option<(&str, i32)> {
        let combiner = &self.gvcfBlockCombiner;
        let contig = combiner.getCurrentContig()?;
        let position = combiner.getVcfOutputEnd();
        (position != 0).then_some((contig, position))
    }

    pub(crate) fn siteOverlapsBuffer(&self, vc: &VariantContext) -> bool {
        let combiner = &self.gvcfBlockCombiner;
        !combiner.isBufferEmpty()
            && Some(vc.getContig()) == combiner.getCurrentContig()
            && vc.getStart() <= combiner.getBufferEnd()
            && vc.getStart() >= combiner.getBufferStart()
    }

    pub(crate) fn close(&mut self) -> HtsResult<()> {
        let result = self.gvcfBlockCombiner.signalEndOfInput().and_then(|_| self.output());
        // The underlying writer is closed in a finally block.
        self.underlyingWriter.close().map_err(writerError)?;
        result
    }
}
