//! Location, base pileup and sample stratification at one locus.
#![allow(non_snake_case)]
use crate::read_pileup::{ReadPileup, SamplePileup, SampleRead};
use crate::{
    assembly_region_evaluator::PileupElement, failure::HtsResult,
    has_genome_location::HasGenomeLocation, locus_walker_context::PileupElement as Row,
    simple_interval::SimpleInterval,
};
use std::borrow::Cow;

/// A known single sample bypasses read-group inspection. Otherwise, the
/// LinkedHashMap in AlignmentContext preserves ReadPileup's entry order.
pub fn splitContextBySampleName<'a, R: SampleRead + ?Sized>(
    pileup: &ReadPileup<'a, R>,
    assumedSingleSample: Option<&'a str>,
) -> HtsResult<Vec<SamplePileup<'a, R>>> {
    if let Some(name) = assumedSingleSample {
        return Ok(vec![SamplePileup {
            name,
            elements: Cow::Borrowed(pileup.elements()),
        }]);
    }
    let mut groups = pileup.splitBySample(None)?;
    groups.retain(|group| !group.elements.is_empty());
    Ok(groups)
}

pub struct AlignmentContext<'a> {
    pub interval: &'a SimpleInterval,
    pub(crate) elements: &'a [Row],
}

impl HasGenomeLocation for AlignmentContext<'_> {
    type Location = SimpleInterval;

    fn getLocation(&self) -> &SimpleInterval {
        self.interval
    }
}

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

impl<'a> AlignmentContext<'a> {
    /// Resolve the shared read view at the current CIGAR operation once per
    /// pileup entry. Both assembly callers use the same reference offsets.
    pub(crate) fn activityElements(
        &self,
    ) -> HtsResult<
        Vec<
            crate::pileup_element::PileupElement<
                'a,
                crate::locus_read_native::LocusRead<'static, ()>,
            >,
        >,
    > {
        use crate::failure::Failure;
        self.elements
            .iter()
            .map(|row| {
                let details = row
                    .read
                    .as_ref()
                    .ok_or_else(|| Failure(3, "Missing activity read".into()))?;
                let read = details
                    .activity
                    .as_deref()
                    .ok_or_else(|| Failure(3, "Missing activity CIGAR".into()))?;
                read.atReferenceOffset(row.offset, self.getStart().wrapping_sub(details.start))
            })
            .collect()
    }
}
