//! Spark's two-bit source crops queries at the end of the contig. The
//! underlying TwoBitReference itself requires a completely valid interval.
#![allow(non_snake_case)]
use crate::{
    failure::{Failure, HtsResult},
    reference_spark_source::ReferenceSparkSource,
    simple_interval::SimpleInterval,
    two_bit_reference::{TwoBitReference, TWO_BIT_EXTENSION},
    utils_reference_bases_native::ReferenceBases,
    variant_walker::native::user,
};
use ruhtsjdk::htsjdk::{
    io::{HtsPath, IOPath},
    samtools::SAMSequenceDictionary,
};
use std::{borrow::Cow, path::Path};

pub struct ReferenceTwoBitSparkSource<'p> {
    referencePath: &'p Path,
    twoBitFile: TwoBitReference,
}

impl<'p> ReferenceTwoBitSparkSource<'p> {
    pub fn new(spec: &'p HtsPath) -> HtsResult<Self> {
        if !Self::isTwoBit(spec) {
            return Err(Failure(3, "java.lang.IllegalArgumentException: ReferenceTwoBitSource can only take .2bit files".into()));
        }
        Ok(Self {
            referencePath: spec.toPath().map_err(user)?,
            twoBitFile: TwoBitReference::new(spec)?,
        })
    }

    pub fn isTwoBit(spec: &HtsPath) -> bool {
        spec.getURIPath().is_some_and(|name| name.ends_with(TWO_BIT_EXTENSION))
    }

    pub fn getReferencePath(&self) -> &'p Path {
        self.referencePath
    }

    pub(crate) fn dictionaryOnly(spec: &HtsPath) -> HtsResult<SAMSequenceDictionary> {
        TwoBitReference::dictionaryOnly(spec)
    }

    fn cropIntervalAtContigEnd<'i>(
        &self,
        interval: &'i SimpleInterval,
    ) -> HtsResult<Cow<'i, SimpleInterval>> {
        let name = interval.getContig();
        let contig = self.twoBitFile.getSequenceDictionary().getSequence(name)
            .ok_or_else(|| Failure(3, format!(
                "java.lang.IllegalArgumentException: Contig {name} not found in reference dictionary"
            )))?;
        if interval.getEnd() <= contig.getSequenceLength() {
            return Ok(Cow::Borrowed(interval));
        }
        SimpleInterval::new(Some(name), interval.getStart(), contig.getSequenceLength())
            .map(Cow::Owned)
            .map_err(|error| Failure(3, error.to_string()))
    }
}

impl ReferenceSparkSource for ReferenceTwoBitSparkSource<'_> {
    fn getReferenceBases<'i>(&self, interval: &'i SimpleInterval) -> HtsResult<ReferenceBases<'i>> {
        let query = self.cropIntervalAtContigEnd(interval)?;
        let sequence = self.twoBitFile.getReferenceBases(&query)?;
        ReferenceBases::withInterval(sequence, query)
    }

    fn getReferenceSequenceDictionary(
        &self,
        _optReadSequenceDictionaryToMatch: Option<&SAMSequenceDictionary>,
    ) -> HtsResult<Option<SAMSequenceDictionary>> {
        Ok(Some(self.twoBitFile.getSequenceDictionary().clone()))
    }
}
