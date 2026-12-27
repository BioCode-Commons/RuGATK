//! Early termination of the filtered, transformed read stream.
#![allow(non_snake_case)]
use crate::{
    failure::HtsResult,
    read_walker_context::{ReadFeatureContext, ReadReferenceContext},
    read_walker_spark::getReadInterval,
    reference_context_native::ReferenceContext,
    simple_interval::SimpleInterval,
};
use ruhtsjdk::htsjdk::samtools::SAMRecord;

pub trait PartialReadWalker<F = ()> {
    fn shouldExitEarly(&mut self, read: &mut SAMRecord) -> HtsResult<bool>;
    fn apply(
        &mut self,
        read: SAMRecord,
        reference: ReadReferenceContext<'_>,
        features: ReadFeatureContext<'_, F>,
    ) -> HtsResult<()>;

    /// The caller supplies the same transformed stream and counting filter as ReadWalker.
    fn traverse(
        &mut self,
        reads: impl IntoIterator<Item = HtsResult<SAMRecord>>,
        mut reference: Option<&mut ReferenceContext>,
        mut features: Option<&mut F>,
        mut progress: impl FnMut(Option<&SimpleInterval>) -> HtsResult<()>,
    ) -> HtsResult<()> {
        breakableForEach(reads, |mut read| {
            if self.shouldExitEarly(&mut read)? {
                return Ok(true);
            }
            let interval = getReadInterval(&read)?;
            self.apply(
                read,
                ReadReferenceContext {
                    interval: interval.as_ref(),
                    reference: reference.as_deref_mut(),
                },
                ReadFeatureContext {
                    interval: interval.as_ref(),
                    source: features.as_deref_mut(),
                },
            )?;
            progress(interval.as_ref())?;
            Ok(false)
        })
    }
}

fn breakableForEach<T>(
    stream: impl IntoIterator<Item = HtsResult<T>>,
    mut consumer: impl FnMut(T) -> HtsResult<bool>,
) -> HtsResult<()> {
    for item in stream {
        if consumer(item?)? {
            break;
        }
    }
    Ok(())
}
