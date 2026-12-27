//! Location, base pileup and sample stratification at one locus.
#![allow(non_snake_case)]
use crate::read_pileup::{ReadPileup, SamplePileup, SampleRead};
#[cfg(feature = "htsjdk-jni")]
use crate::reference_types::HtsResult;
#[cfg(all(feature = "jvm-free", not(feature = "htsjdk-jni")))]
use crate::{
    assembly_region_evaluator::PileupElement, failure::HtsResult,
    has_genome_location::HasGenomeLocation, locus_walker_context::PileupElement as Row,
    simple_interval::SimpleInterval,
};
#[cfg(feature = "htsjdk-jni")]
use jni::JNIEnv;
use std::borrow::Cow;

/// A known single sample bypasses read-group inspection. Otherwise, the
/// LinkedHashMap in AlignmentContext preserves ReadPileup's entry order.
pub fn splitContextBySampleName<'a, R: SampleRead + ?Sized>(
    #[cfg(feature = "htsjdk-jni")] env: &mut JNIEnv,
    pileup: &ReadPileup<'a, R>,
    assumedSingleSample: Option<&'a str>,
) -> HtsResult<Vec<SamplePileup<'a, R>>> {
    if let Some(name) = assumedSingleSample {
        return Ok(vec![SamplePileup {
            name,
            elements: Cow::Borrowed(pileup.elements()),
        }]);
    }
    #[cfg(feature = "htsjdk-jni")]
    let mut groups = pileup.splitBySample(env, None)?;
    #[cfg(all(feature = "jvm-free", not(feature = "htsjdk-jni")))]
    let mut groups = pileup.splitBySample(None)?;
    groups.retain(|group| !group.elements.is_empty());
    Ok(groups)
}

#[cfg(all(feature = "jvm-free", not(feature = "htsjdk-jni")))]
pub struct AlignmentContext<'a> {
    pub interval: &'a SimpleInterval,
    pub(crate) elements: &'a [Row],
}

#[cfg(all(feature = "jvm-free", not(feature = "htsjdk-jni")))]
impl HasGenomeLocation for AlignmentContext<'_> {
    type Location = SimpleInterval;

    fn getLocation(&self) -> &SimpleInterval {
        self.interval
    }
}

#[cfg(all(feature = "jvm-free", not(feature = "htsjdk-jni")))]
impl AlignmentContext<'_> {
    pub fn size(&self) -> i32 {
        self.elements.len() as i32
    }

    pub fn getContig(&self) -> &str {
        self.getLocation().getContig()
    }

    pub fn getStart(&self) -> i32 {
        self.getLocation().getStart()
    }

    pub fn getEnd(&self) -> i32 {
        self.getLocation().getEnd()
    }

    pub fn getPosition(&self) -> i64 {
        i64::from(self.getStart())
    }

    pub fn getBasePileup(&self) -> impl ExactSizeIterator<Item = PileupElement<'_>> {
        self.elements.iter().map(PileupElement)
    }
}
