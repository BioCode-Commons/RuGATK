//! GenomicsDBOptions for GATK tools using the default GenomicsDBArgumentCollection.
pub(crate) struct GenomicsDBOptions<'a> {
    pub(crate) reference: Option<&'a str>,
}
