//! BaseRecalibrator read filters, traversal and final report order.
#![allow(non_snake_case)]
#[cfg(feature = "jvm-free")]
#[path = "BaseRecalibrator/native.rs"]
pub(crate) mod native;
pub const fn requiresReference() -> bool {
    true
}

pub const fn getBQSRSpecificReadFilterList() -> [&'static str; 6] {
    [
        "MAPPING_QUALITY_NOT_ZERO",
        "MAPPING_QUALITY_AVAILABLE",
        "MAPPED",
        "NOT_SECONDARY_ALIGNMENT",
        "NOT_DUPLICATE",
        "PASSES_VENDOR_QUALITY_CHECK",
    ]
}

/// Operations belonging to the surrounding walker, engine, feature source and report writer.
pub trait Walker {
    type Error;
    type Read;
    type Features;
    fn apply_forced_platform(&mut self) -> Result<(), Self::Error>;
    fn warn_on_non_illumina_read_groups(&mut self) -> Result<(), Self::Error>;
    fn create_engine(&mut self) -> Result<(), Self::Error>;
    fn log_covariates(&mut self) -> Result<(), Self::Error>;
    fn open_reference(&mut self) -> Result<(), Self::Error>;
    fn process_read(
        &mut self,
        read: Self::Read,
        features: Self::Features,
    ) -> Result<(), Self::Error>;
    fn finalize_data(&mut self) -> Result<(), Self::Error>;
    fn info(&mut self, message: &str) -> Result<(), Self::Error>;
    fn quantize_quality_scores(&mut self) -> Result<(), Self::Error>;
    fn generate_report(&mut self) -> Result<(), Self::Error>;
    fn num_reads_processed(&mut self) -> Result<i64, Self::Error>;
}

pub fn onTraversalStart<W: Walker>(walker: &mut W) -> Result<(), W::Error> {
    walker.apply_forced_platform()?;
    walker.warn_on_non_illumina_read_groups()?;
    walker.create_engine()?;
    walker.log_covariates()?;
    walker.open_reference()
}
pub fn apply<W: Walker>(
    walker: &mut W,
    read: W::Read,
    features: W::Features,
) -> Result<(), W::Error> {
    walker.process_read(read, features)
}
pub fn onTraversalSuccess<W: Walker>(walker: &mut W) -> Result<&'static str, W::Error> {
    walker.finalize_data()?;
    walker.info("Calculating quantized quality scores...")?;
    walker.quantize_quality_scores()?;
    walker.info("Writing recalibration report...")?;
    walker.generate_report()?;
    walker.info("...done!")?;
    let n = walker.num_reads_processed()?;
    walker.info(&format!(
        "BaseRecalibrator was able to recalibrate {n} reads"
    ))?;
    Ok("SUCCESS")
}
