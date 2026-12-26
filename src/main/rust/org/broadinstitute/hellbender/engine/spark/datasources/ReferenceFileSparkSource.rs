//! Local FASTA branch of ReferenceFileSparkSource. Unlike the normalized
//! ReferenceContext cache, this interface preserves masking and IUPAC bytes.
#![allow(non_snake_case)]
use crate::{
    failure::{Failure, HtsResult},
    reference_spark_source::ReferenceSparkSource,
    simple_interval::SimpleInterval,
    utils_reference_bases_native::ReferenceBases,
    variant_walker::native::user,
};
use ruhtsjdk::htsjdk::{
    io::{HtsPath, IOPath},
    samtools::{
        reference::{ReferenceSequenceFile, ReferenceSequenceFileFactory},
        SAMSequenceDictionary,
    },
};
use std::path::Path;

pub struct ReferenceFileSparkSource<'p> {
    referencePath: &'p Path,
}

impl<'p> ReferenceFileSparkSource<'p> {
    pub fn new(spec: &'p HtsPath) -> HtsResult<Self> {
        let referencePath = spec.toPath().map_err(user)?;
        if !referencePath.exists() {
            return Err(user(format!(
                "The specified fasta file ({}) does not exist.",
                spec.getRawInputString()
            )));
        }
        Ok(Self { referencePath })
    }

    pub fn getReferencePath(&self) -> &'p Path {
        self.referencePath
    }

    fn withReference<T>(
        &self,
        read: impl FnOnce(&mut dyn ReferenceSequenceFile) -> HtsResult<T>,
    ) -> HtsResult<T> {
        let mut source = ReferenceSequenceFileFactory::getReferenceSequenceFile(self.getReferencePath())
            .map_err(|error| Failure(3, error.toString()))?;
        let result = read(source.as_mut());
        let closed = source.close();
        let value = result?;
        closed.map_err(|error| Failure(3, format!("java.io.IOException: {error}")))?;
        Ok(value)
    }
}

impl ReferenceSparkSource for ReferenceFileSparkSource<'_> {
    fn getReferenceBases<'i>(&self, interval: &'i SimpleInterval) -> HtsResult<ReferenceBases<'i>> {
        self.withReference(|file| {
            let seq = file.getSubsequenceAt(
                interval.getContig(),
                i64::from(interval.getStart()),
                i64::from(interval.getEnd()),
            )
            .map_err(|error| Failure(3, error.toString()))?
            .ok_or_else(|| user(format!("Unable to fetch reference bases for {interval}")))?;
            ReferenceBases::new(seq, interval)
        })
    }

    fn getReferenceSequenceDictionary(
        &self,
        _optReadSequenceDictionaryToMatch: Option<&SAMSequenceDictionary>,
    ) -> HtsResult<Option<SAMSequenceDictionary>> {
        self.withReference(|file| Ok(file.getSequenceDictionary().cloned()))
    }
}
