//! Local implementation of the indexed known-sites join. Fetch an overlapping
//! record only once per lookahead window; do not assume reads are sorted.
#![allow(non_snake_case)]
use crate::{
    failure::HtsResult, feature_context_native::FeatureContext, queryname_sam::exception,
    variant_walker::native::user,
};
use ruhtsjdk::htsjdk::{
    io::{HtsPath, IOPath},
    samtools::SAMRecord,
    variant::vcf::VCFFileReader,
};
const DEFAULT_QUERY_LOOKAHEAD_BASES: i32 = 100_000;
pub(crate) struct JoinReadsWithVariants {
    features: FeatureContext,
}
impl JoinReadsWithVariants {
    pub(crate) fn join(paths: &[String]) -> HtsResult<Self> {
        let mut sources = Vec::new();
        for raw in paths {
            if !raw.ends_with(".vcf") && !raw.ends_with(".vcf.gz") {
                return Err(exception(
                    "java.lang.IllegalArgumentException",
                    "Unrecognized known sites file extension. Must be .vcf or .vcf.gz",
                ));
            }
            let file = HtsPath::new(raw).map_err(user)?;
            let path = file.toPath().map_err(user)?;
            if !path.exists() {
                let uri = file.getURI().replacen("file:///", "file:/", 1);
                return Err(exception(
                    "java.io.FileNotFoundException",
                    format!("File {uri} does not exist"),
                ));
            }
            sources.push(VCFFileReader::new(path).map_err(user)?);
        }
        Ok(Self {
            features: FeatureContext::withVariants(sources, DEFAULT_QUERY_LOOKAHEAD_BASES),
        })
    }
    pub(crate) fn getVariantsOverlappingRead(
        &mut self,
        read: &SAMRecord,
    ) -> HtsResult<&[(i32, i32)]> {
        self.features.getValues(read)
    }
    pub(crate) fn close(self) -> HtsResult<()> {
        self.features.close()
    }
}
