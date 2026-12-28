//! GATK 4.7.0.0 ReferenceHadoopSparkSource. Only the URI is carried
//! between tasks. Resolution and opening happen separately on each request.
#![allow(non_snake_case)]
use crate::{
    failure::{Failure, HtsResult},
    reference_spark_source::ReferenceSparkSource,
    simple_interval::SimpleInterval,
    utils_reference_bases_native::ReferenceBases,
};
use ruhtsjdk::htsjdk::{
    io::{HtsPath, IOPath},
    samtools::{
        reference::{ReferenceSequenceFile, ReferenceSequenceFileFactory},
        SAMSequenceDictionary,
    },
};

pub struct ReferenceHadoopSparkSource {
    referenceURI: Box<str>,
}

impl ReferenceHadoopSparkSource {
    pub fn new(referencePathSpecifier: &HtsPath) -> Self {
        Self {
            referenceURI: referencePathSpecifier.getURI().into(),
        }
    }

    // The bundled hdfs.jsr203 provider rejects URIs without a host when
    // the default filesystem is local. Never reinterpret HDFS as a local file.
    pub(crate) fn hdfsFailure(&self) -> Failure {
        let authority = self.referenceURI.split_once(':')
            .and_then(|(_, rest)| rest.strip_prefix("//"))
            .and_then(|rest| rest.split(['/', '?', '#']).next())
            .unwrap_or_default();
        if authority.is_empty() {
            return Failure(3, "java.lang.NullPointerException: Null host not permitted if default Hadoop filesystem is not HDFS.".into());
        }
        Failure(69, "HDFS Spark references are unavailable.".into())
    }

    fn open(&self) -> HtsResult<Box<dyn ReferenceSequenceFile>> {
        let path = HtsPath::new(&self.referenceURI)
            .map_err(|err| Failure(3, format!("{}: {err}", err.className())))?;
        if path.getScheme().eq_ignore_ascii_case("hdfs") {
            return Err(self.hdfsFailure());
        }
        if !path.getScheme().eq_ignore_ascii_case("file") {
            return Err(Failure(69, "Remote Spark references are unavailable.".into()));
        }
        let file = path.toPath()
            .map_err(|err| Failure(3, format!("{}: {err}", err.className())))?;
        ReferenceSequenceFileFactory::getReferenceSequenceFile(file)
            .map_err(|err| Failure(3, err.toString()))
    }
}

impl ReferenceSparkSource for ReferenceHadoopSparkSource {
    fn getReferenceBases<'i>(&self, interval: &'i SimpleInterval) -> HtsResult<ReferenceBases<'i>> {
        let sequence = self.open()?.getSubsequenceAt(
            interval.getContig(),
            i64::from(interval.getStart()),
            i64::from(interval.getEnd()),
        )
        .map_err(|err| Failure(3, err.toString()))?
        .ok_or_else(|| Failure(3, "java.lang.NullPointerException: Cannot invoke \"htsjdk.samtools.reference.ReferenceSequence.getBases()\" because \"sequence\" is null".into()))?;
        ReferenceBases::new(sequence, interval)
    }

    fn getReferenceSequenceDictionary(
        &self,
        _optReadSequenceDictionaryToMatch: Option<&SAMSequenceDictionary>,
    ) -> HtsResult<Option<SAMSequenceDictionary>> {
        Ok(self.open()?.getSequenceDictionary().cloned())
    }
}
