//! GATK 4.7.0.0 ReferenceHadoopSparkSource. Only the URI is carried
//! between tasks. Resolution and opening happen separately on each request.
//! Native file URIs are supported. No remote HDFS provider is bundled.
#![allow(non_snake_case)]
use crate::{
    failure::{Failure, HtsResult},
    gatk_path::{GATKPath, HDFS_SCHEME},
    reference_spark_source::{readReferenceBases, ReferenceSparkSource},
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

    // The upstream provider rejects a missing host on local filesystems.
    // Never interpret the path component of an HDFS URI as a local file.
    pub(crate) fn hdfsFailure(uri: &str) -> Failure {
        let authority = uri.split_once(':')
            .and_then(|(_, rest)| rest.strip_prefix("//"))
            .and_then(|rest| rest.split(['/', '?', '#']).next())
            .unwrap_or_default();
        let server = authority.rsplit('@').next().unwrap_or_default();
        if server.is_empty() || server.starts_with(':') {
            return Failure(3, "java.lang.NullPointerException: Null host not permitted if default Hadoop filesystem is not HDFS.".into());
        }
        Failure(69, "HDFS Spark references are unavailable.".into())
    }

    fn open(&self) -> HtsResult<Box<dyn ReferenceSequenceFile>> {
        let path = GATKPath::new(&self.referenceURI)?;
        let scheme = path.asHtsPath().getScheme();
        if scheme.eq_ignore_ascii_case(HDFS_SCHEME) {
            return Err(Self::hdfsFailure(&self.referenceURI));
        }
        if !scheme.eq_ignore_ascii_case("file") {
            return Err(Failure(69, "Remote Spark references are unavailable.".into()));
        }
        ReferenceSequenceFileFactory::getReferenceSequenceFile(path.toPath()?)
            .map_err(|err| Failure(3, err.toString()))
    }
}

impl ReferenceSparkSource for ReferenceHadoopSparkSource {
    fn getReferenceBases<'i>(&self, interval: &'i SimpleInterval) -> HtsResult<ReferenceBases<'i>> {
        readReferenceBases(self.open()?.as_mut(), interval, || Failure(
            3, "java.lang.NullPointerException: Cannot invoke \"htsjdk.samtools.reference.ReferenceSequence.getBases()\" because \"sequence\" is null".into(),
        ))
    }

    fn getReferenceSequenceDictionary(
        &self,
        _optReadSequenceDictionaryToMatch: Option<&SAMSequenceDictionary>,
    ) -> HtsResult<Option<SAMSequenceDictionary>> {
        Ok(self.open()?.getSequenceDictionary().cloned())
    }
}
