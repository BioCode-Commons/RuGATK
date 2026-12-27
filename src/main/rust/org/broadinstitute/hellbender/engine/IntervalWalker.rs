//! Local interval traversal over the intervals already resolved by GATKTool.
//! Each context borrows its source for one apply call.
#![allow(non_snake_case)]

use crate::{
    failure::{Failure, HtsResult},
    feature_context_native::FeatureContext as Features,
    indexed_bam_source::IndexedBam,
    read_walker_native::wellformedReadFilter,
    reads_context::ReadsContext,
    reference_context_native::ReferenceContext as Reference,
    simple_interval::SimpleInterval,
    walker_base::WalkerBase,
};
use ruhtsjdk::htsjdk::{
    samtools::{SAMRecord, SAMSequenceDictionary},
    variant::{variantcontext::VariantContext, vcf::VCFFileReader},
};
use std::{borrow::Cow, ops::Deref};

pub type ReadFilter = fn(&SAMRecord, &SAMSequenceDictionary) -> HtsResult<bool>;

pub struct IntervalWalker {
    reads: Option<IndexedBam>,
    reference: Option<Reference>,
    features: Option<Features>,
}

impl Deref for IntervalWalker {
    type Target = WalkerBase;

    fn deref(&self) -> &Self::Target {
        &WalkerBase
    }
}

impl IntervalWalker {
    pub fn requiresIntervals(&self) -> bool {
        true
    }

    pub fn getProgressMeterRecordLabel(&self) -> &'static str {
        "intervals"
    }

    fn initializeFeatures(readers: Vec<VCFFileReader>) -> Option<Features> {
        (!readers.is_empty()).then(|| Features::withVariants(readers, 0))
    }

    /// Take ownership after the engine has validated inputs and dictionaries.
    pub fn onStartup(
        reads: Option<IndexedBam>,
        reference: Option<Reference>,
        variants: Vec<VCFFileReader>,
    ) -> Self {
        Self {
            reads,
            reference,
            features: Self::initializeFeatures(variants),
        }
    }

    pub fn traverse(
        &mut self,
        userIntervals: &[SimpleInterval],
        apply: impl FnMut(
            &SimpleInterval,
            ReadsContext<'_>,
            ReferenceContext<'_>,
            FeatureContext<'_>,
        ) -> HtsResult<()>,
        progress: impl FnMut(Option<&SimpleInterval>) -> HtsResult<()>,
    ) -> HtsResult<()> {
        self.traverseWithFilter(userIntervals, || Ok(Some(wellformedReadFilter)), apply, progress)
    }

    /// The caller may supply its configured filter instead of GATKTool's
    /// default WellformedReadFilter. Resolve it once, even for an empty list.
    pub fn traverseWithFilter(
        &mut self,
        userIntervals: &[SimpleInterval],
        makeReadFilter: impl FnOnce() -> HtsResult<Option<ReadFilter>>,
        mut apply: impl FnMut(
            &SimpleInterval,
            ReadsContext<'_>,
            ReferenceContext<'_>,
            FeatureContext<'_>,
        ) -> HtsResult<()>,
        mut progress: impl FnMut(Option<&SimpleInterval>) -> HtsResult<()>,
    ) -> HtsResult<()> {
        let readFilter = makeReadFilter()?;
        for interval in userIntervals {
            apply(
                interval,
                ReadsContext::new(self.reads.as_mut(), Some(interval), readFilter),
                ReferenceContext {
                    source: self.reference.as_mut(),
                    interval,
                    window: Cow::Borrowed(interval),
                },
                FeatureContext {
                    source: self.features.as_mut(),
                    interval,
                },
            )?;
            progress(Some(interval))?;
        }
        Ok(())
    }

    pub fn onShutdown(self) -> HtsResult<()> {
        if let Some(reference) = self.reference {
            reference.close()?;
        }
        if let Some(reads) = self.reads {
            reads.close()?;
        }
        if let Some(features) = self.features {
            features.close()?;
        }
        Ok(())
    }
}

pub struct ReferenceContext<'a> {
    source: Option<&'a mut Reference>,
    interval: &'a SimpleInterval,
    window: Cow<'a, SimpleInterval>,
}

impl ReferenceContext<'_> {
    pub fn hasBackingDataSource(&self) -> bool {
        self.source.is_some()
    }

    pub fn getInterval(&self) -> &SimpleInterval {
        self.interval
    }

    pub fn getWindow(&self) -> &SimpleInterval {
        &self.window
    }

    pub fn numWindowLeadingBases(&self) -> i32 {
        self.interval.getStart() - self.window.getStart()
    }

    pub fn numWindowTrailingBases(&self) -> i32 {
        self.window.getEnd() - self.interval.getEnd()
    }

    pub fn setWindow(&mut self, leading: i32, trailing: i32) -> HtsResult<()> {
        if leading < 0 || trailing < 0 {
            let reason = if leading < 0 {
                "starts after"
            } else {
                "ends before"
            };
            return Err(Failure(3, format!(
                "org.broadinstitute.hellbender.exceptions.GATKException: Reference window {reason} the current interval"
            )));
        }
        if leading == 0 && trailing == 0 {
            self.window = Cow::Borrowed(self.interval);
            return Ok(());
        }
        let source = self.source.as_ref().ok_or_else(|| Failure(3,
            "java.lang.NullPointerException: Cannot invoke \"org.broadinstitute.hellbender.engine.ReferenceDataSource.getSequenceDictionary()\" because \"this.dataSource\" is null".into()
        ))?;
        let contig = self.interval.getContig();
        let sequence = source.getSequenceDictionary()?.getSequence(contig).ok_or_else(|| {
            Failure(2, format!("Given reference file does not have data at the requested contig({contig})!"))
        })?;
        let start = self.interval.getStart().wrapping_sub(leading).max(1);
        let end = self
            .interval
            .getEnd()
            .wrapping_add(trailing)
            .min(sequence.getSequenceLength());
        self.window = Cow::Owned(
            SimpleInterval::new(Some(contig), start, end)
                .map_err(|error| Failure(3, error.to_string()))?,
        );
        Ok(())
    }

    pub fn getBases(&mut self) -> HtsResult<Cow<'_, [u8]>> {
        let Some(source) = self.source.as_deref_mut() else {
            return Ok(Cow::Borrowed(&[]));
        };
        source.getWindowBases(
            self.window.getContig(),
            self.window.getStart(),
            self.window.getEnd(),
        )
    }
}

pub struct FeatureContext<'a> {
    source: Option<&'a mut Features>,
    interval: &'a SimpleInterval,
}

impl FeatureContext<'_> {
    pub fn hasBackingDataSource(&self) -> bool {
        self.source.is_some()
    }

    pub fn getInterval(&self) -> &SimpleInterval {
        self.interval
    }

    /// Query all supplied local variant inputs in their original argument order.
    pub fn getValues(&mut self) -> HtsResult<Vec<VariantContext>> {
        match self.source.as_deref_mut() {
            Some(source) => source.variantsForInterval(self.interval),
            None => Ok(Vec::new()),
        }
    }
}
