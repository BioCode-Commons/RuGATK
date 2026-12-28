//! Select the FASTA, Hadoop or in-memory two-bit reference implementation.
#![allow(non_snake_case)]
use crate::{
    failure::HtsResult,
    reference_file_spark_source::ReferenceFileSparkSource,
    reference_hadoop_spark_source::ReferenceHadoopSparkSource,
    reference_spark_source::ReferenceSparkSource,
    reference_two_bit_spark_source::ReferenceTwoBitSparkSource,
    simple_interval::SimpleInterval,
    utils_reference_bases_native::ReferenceBases,
    variant_walker::native::user,
};
use ruhtsjdk::htsjdk::{
    io::{HtsPath, IOPath},
    samtools::SAMSequenceDictionary,
};
use std::path::Path;

enum Source<'p> {
    Fasta(ReferenceFileSparkSource<'p>),
    Hadoop(ReferenceHadoopSparkSource),
    TwoBit(Box<ReferenceTwoBitSparkSource<'p>>),
}

pub struct ReferenceMultiSparkSource<'p, F> {
    referenceSource: Source<'p>,
    referenceWindowFunction: F,
}

impl<'p, F> ReferenceMultiSparkSource<'p, F> {
    pub fn new(spec: &'p HtsPath, referenceWindowFunction: F) -> HtsResult<Self> {
        if ReferenceTwoBitSparkSource::isTwoBit(spec) {
            return Ok(Self {
                referenceSource: Source::TwoBit(Box::new(ReferenceTwoBitSparkSource::new(spec)?)),
                referenceWindowFunction,
            });
        }
        Self::fromFasta(spec, referenceWindowFunction)
    }

    /// For callers that already dispatched two-bit references separately.
    pub(crate) fn fromFasta(spec: &'p HtsPath, referenceWindowFunction: F) -> HtsResult<Self> {
        if !spec.isFasta() {
            return Err(user(format!(
                "Couldn't read the given reference, reference must be a .fasta or .2bit file.\n Reference provided was: {}",
                spec.getRawInputString()
            )));
        }
        let referenceSource = if spec.getScheme() == "hdfs" {
            Source::Hadoop(ReferenceHadoopSparkSource::new(spec))
        } else {
            Source::Fasta(ReferenceFileSparkSource::new(spec)?)
        };
        Ok(Self {
            referenceSource,
            referenceWindowFunction,
        })
    }

    /// Only sources backed by a local file can be passed to a local reads reader.
    pub fn getReferencePath(&self) -> HtsResult<&'p Path> {
        match &self.referenceSource {
            Source::Fasta(file) => Ok(file.getReferencePath()),
            Source::Hadoop(file) => Err(file.hdfsFailure()),
            Source::TwoBit(file) => Ok(file.getReferencePath()),
        }
    }

    pub fn getReferenceWindowFunction(&self) -> &F {
        &self.referenceWindowFunction
    }
}

impl<F> ReferenceSparkSource for ReferenceMultiSparkSource<'_, F> {
    fn getReferenceBases<'i>(&self, interval: &'i SimpleInterval) -> HtsResult<ReferenceBases<'i>> {
        match &self.referenceSource {
            Source::Fasta(file) => file.getReferenceBases(interval),
            Source::Hadoop(file) => file.getReferenceBases(interval),
            Source::TwoBit(file) => file.getReferenceBases(interval),
        }
    }

    fn getReferenceSequenceDictionary(
        &self,
        optReadSequenceDictionaryToMatch: Option<&SAMSequenceDictionary>,
    ) -> HtsResult<Option<SAMSequenceDictionary>> {
        match &self.referenceSource {
            Source::Fasta(file) => file.getReferenceSequenceDictionary(optReadSequenceDictionaryToMatch),
            Source::Hadoop(file) => file.getReferenceSequenceDictionary(optReadSequenceDictionaryToMatch),
            Source::TwoBit(file) => file.getReferenceSequenceDictionary(optReadSequenceDictionaryToMatch),
        }
    }
}
