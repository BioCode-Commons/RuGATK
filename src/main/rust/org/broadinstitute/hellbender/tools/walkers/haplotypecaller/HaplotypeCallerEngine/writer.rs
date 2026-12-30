//! HC output-mode wrapper. BP_RESOLUTION emits individual records; only GVCF
//! combines reference blocks. The underlying writer owns format/index/MD5 I/O.
use crate::{
    failure::{Failure, HtsResult},
    gvcf_writer_native::GVCFWriter,
    reference_confidence_mode::ReferenceConfidenceMode,
    variant_walker_base_native::writerError,
};
use ruhtsjdk::htsjdk::variant::{
    variantcontext::{writer::VariantContextWriter, VariantContext},
    vcf::VCFHeader,
};

pub fn defaultGQBands() -> Vec<i32> {
    (1..=60).chain([70, 80, 90, 99]).collect()
}

pub enum HaplotypeCallerWriter<W: VariantContextWriter> {
    Plain(W),
    Blocks(GVCFWriter<W>),
}

impl<W: VariantContextWriter> HaplotypeCallerWriter<W> {
    pub fn new(
        writer: W,
        mode: ReferenceConfidenceMode,
        gqBands: &[i32],
        floorBlocks: bool,
    ) -> HtsResult<Self> {
        if mode != ReferenceConfidenceMode::GVCF {
            return Ok(Self::Plain(writer));
        }
        GVCFWriter::new(writer, gqBands, floorBlocks).map(Self::Blocks).map_err(|error| {
            let message = error.1.strip_prefix("java.lang.IllegalArgumentException: ")
                .unwrap_or(&error.1);
            Failure(1, format!("Argument GQBands has a bad value: are malformed: {message}"))
        })
    }

    pub fn writeHeader(&mut self, header: &mut VCFHeader) -> HtsResult<()> {
        match self {
            Self::Plain(writer) => writer.writeHeader(header).map_err(writerError),
            Self::Blocks(writer) => writer.writeHeader(header),
        }
    }

    pub fn add(&mut self, record: VariantContext) -> HtsResult<()> {
        match self {
            Self::Plain(writer) => writer.add(record).map_err(writerError),
            Self::Blocks(writer) => writer.add(record),
        }
    }

    pub fn close(&mut self) -> HtsResult<()> {
        match self {
            Self::Plain(writer) => writer.close().map_err(writerError),
            Self::Blocks(writer) => writer.close(),
        }
    }
}
