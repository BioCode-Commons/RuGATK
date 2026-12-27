//! Apply the delegated transformer once per partition element.
use crate::{failure::HtsResult, read_transformer::ReadTransformer};
use ruhtsjdk::htsjdk::samtools::SAMRecord;
pub struct ReadTransformerSparkifier<T> {
    transformer: T,
}
impl<T: ReadTransformer> ReadTransformerSparkifier<T> {
    pub fn new(transformer: T) -> Self {
        Self { transformer }
    }
    pub fn call(&self, mut read: SAMRecord) -> HtsResult<SAMRecord> {
        self.transformer.apply(&mut read)?;
        Ok(read)
    }
}
