//! GATK's header-independent Spark record codec, under its original package.
//! Its fixed block has no reference indices or bin. The rest is HTSJDK BAM.
#![allow(non_snake_case)]
use crate::failure::{Failure,HtsResult};
use ruhtsjdk::htsjdk::samtools::{
    util::BinaryCodec, BAMFileConstants, BAMRecord, BAMRecordCodec, BinaryCigarCodec,
    BinaryTagCodec, DefaultSAMRecordFactory, SAMRecord, SAMRecordFactory, SAMUtils,
};
use std::{io::{Read,Write},sync::Arc};

pub struct SAMRecordSparkCodec {
    samRecordFactory: Arc<dyn SAMRecordFactory + Send + Sync>,
    decoder: BAMRecordCodec<'static>,
}

pub(crate) fn failure(error: impl std::fmt::Display) -> Failure {
    Failure(3,error.to_string())
}

impl Default for SAMRecordSparkCodec {
    fn default() -> Self { Self::new() }
}
impl Clone for SAMRecordSparkCodec {
    fn clone(&self) -> Self { Self::withFactory(self.samRecordFactory.clone()) }
}
impl SAMRecordSparkCodec {
    pub fn new() -> Self { Self::withFactory(Arc::new(DefaultSAMRecordFactory::new())) }
    pub fn withFactory(samRecordFactory: Arc<dyn SAMRecordFactory + Send + Sync>) -> Self {
        let decoder = BAMRecordCodec::withFactory(None,samRecordFactory.clone());
        Self { samRecordFactory,decoder }
    }

    // Borrow each stream for one call instead of retaining a mutable writer
    // or reader across different Spark records.
    pub fn decode(&self,input: impl Read) -> HtsResult<Option<BAMRecord>> {
        self.decoder.decodeFrom(input).map_err(|err| {
            let kind = err.className();
            failure(match err.getMessage() {
                Some(detail) => format!("{kind}: {detail}"),
                None => kind.to_owned(),
            })
        })
    }

    pub fn encode(&self,output: impl Write,alignment: &SAMRecord) -> HtsResult<()> {
        let readLength = alignment.getReadLength();
        let cigarLength = alignment.getCigarLength().map_err(failure)?;
        let nameLength = alignment.getReadNameLength().map_err(failure)?.wrapping_add(1);
        let mut blockSize = BAMFileConstants::FIXED_BLOCK_SIZE
            .wrapping_add(nameLength)
            .wrapping_add(cigarLength.wrapping_mul(4))
            .wrapping_add(readLength.wrapping_add(1)/2)
            .wrapping_add(readLength);
        let attributesSize = alignment.getAttributesBinarySize();
        if attributesSize != -1 {
            blockSize = blockSize.wrapping_add(attributesSize);
        } else if let Some(head) = alignment.tryGetBinaryAttributes().map_err(failure)? {
            for item in head.iter() {
                blockSize = blockSize.wrapping_add(BinaryTagCodec::getTagSize(item.value()).map_err(failure)?);
            }
        }
        let binary = &mut BinaryCodec::fromOutputStream(output);
        binary.writeInt(blockSize).map_err(failure)?;
        binary.writeInt(SAMRecord::NO_ALIGNMENT_REFERENCE_INDEX).map_err(failure)?;
        binary.writeInt(alignment.getAlignmentStart().wrapping_sub(1)).map_err(failure)?;
        binary.writeUByte(nameLength as i16).map_err(failure)?;
        binary.writeUByte(alignment.getMappingQuality() as i16).map_err(failure)?;
        binary.writeUShort(0).map_err(failure)?;
        binary.writeUShort(cigarLength).map_err(failure)?;
        binary.writeUShort(alignment.getFlags()).map_err(failure)?;
        binary.writeInt(readLength).map_err(failure)?;
        binary.writeInt(SAMRecord::NO_ALIGNMENT_REFERENCE_INDEX).map_err(failure)?;
        binary.writeInt(alignment.getMateAlignmentStart().wrapping_sub(1)).map_err(failure)?;
        binary.writeInt(alignment.getInferredInsertSize()).map_err(failure)?;
        if let Some(bytes) = alignment.getVariableBinaryRepresentation() {
            return binary.writeBytes(bytes).map_err(failure);
        }
        let quals = alignment.tryGetBaseQualities().map_err(failure)?.unwrap_or_default();
        let name = alignment.tryGetReadName().map_err(failure)?
            .ok_or_else(|| failure("java.lang.NullPointerException: Missing read name"))?;
        if !quals.is_empty() && quals.len() as i32 != readLength {
            return Err(failure(format!(
                "java.lang.RuntimeException: Mismatch between read length and quals length writing read {name}; read length: {readLength}; quals length: {}",
                quals.len()
            )));
        }
        binary.writeString(name,false,true).map_err(failure)?;
        for op in BinaryCigarCodec::encode(alignment.getCigar().map_err(failure)?) {
            binary.writeInt(op).map_err(failure)?;
        }
        let bases = alignment.tryGetReadBases().map_err(failure)?.unwrap_or_default();
        binary.writeBytes(&SAMUtils::bytesToCompressedBases(bases).map_err(failure)?).map_err(failure)?;
        if quals.is_empty() {
            let n = usize::try_from(readLength).map_err(failure)?;
            binary.writeBytes(&vec![0xff;n]).map_err(failure)?;
        } else {
            binary.writeBytes(quals).map_err(failure)?;
        }
        if let Some(head) = alignment.tryGetBinaryAttributes().map_err(failure)? {
            let mut tags = BinaryTagCodec::new(binary);
            for item in head.iter() {
                tags.writeTag(item.tag(),item.value(),item.isUnsignedArray()).map_err(failure)?;
            }
        }
        Ok(())
    }
}
