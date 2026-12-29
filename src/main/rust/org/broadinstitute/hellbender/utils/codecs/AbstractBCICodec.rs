//! Common BCI reader operations. The concrete codec supplies the record decoder.
#![allow(non_snake_case)]

use crate::{
    block_compressed_interval_stream::Reader,
    failure::{Failure, HtsResult},
    sv_features_header::SVFeaturesHeader,
};
use ruhtsjdk::htsjdk::tribble::{Feature, FeatureCodecHeader};
use std::io::Read;

pub struct AbstractBCICodec<F: Feature> {
    decoder: fn(&mut Reader) -> HtsResult<F>,
}

impl<F: Feature> AbstractBCICodec<F> {
    pub const fn new(decoder: fn(&mut Reader) -> HtsResult<F>) -> Self {
        Self { decoder }
    }

    pub fn decode(&self, reader: &mut Reader) -> HtsResult<F> {
        (self.decoder)(reader)
    }

    pub fn decodeLoc(&self, reader: &mut Reader) -> HtsResult<F> {
        self.decode(reader)
    }

    pub fn readHeader<'a>(
        &self, reader: &'a Reader,
    ) -> HtsResult<FeatureCodecHeader<&'a SVFeaturesHeader>> {
        reader.getFeatureCodecHeader()
    }

    // GATK's BCI reader obtains the index pointer from the final BGZF
    // member. Both InputStream overloads reject even a readable stream
    // without consuming any of it. Only the seekable reader is supported.
    pub fn makeSourceFromStream(&self, _input: &mut dyn Read) -> HtsResult<Reader> {
        Err(stream_error())
    }

    pub fn makeIndexableSourceFromStream(&self, _input: &mut dyn Read) -> HtsResult<Reader> {
        Err(stream_error())
    }

    pub fn isDone(&self, reader: &Reader) -> bool {
        !reader.hasNext()
    }

    pub fn close(&self, reader: &mut Reader) -> HtsResult<()> {
        reader.close()
    }
}

#[cold]
fn stream_error() -> Failure {
    Failure(
        3,
        "org.broadinstitute.hellbender.exceptions.GATKException: unimplemented method".into(),
    )
}
