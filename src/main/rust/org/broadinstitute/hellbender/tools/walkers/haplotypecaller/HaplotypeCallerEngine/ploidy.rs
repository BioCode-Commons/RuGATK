//! Custom ploidy at the activity site and the unpadded call-region span.
#![allow(non_snake_case)]
use crate::{
    failure::{Failure, HtsResult},
    required_interval_argument_collection::checkIndex,
    simple_count::SimpleCount,
    simple_interval::SimpleInterval,
    variant_walker::native::user,
};
use ruhtsjdk::htsjdk::{
    samtools::{
        util::{Locatable, OverlapDetector},
        SAMSequenceDictionary,
    },
    tribble::{bed::BEDCodec, AbstractFeatureReader},
};
use std::collections::{HashMap, HashSet};

struct Span<'a>(&'a SimpleInterval);
impl Locatable for Span<'_> {
    fn getContig(&self) -> Option<&str> {
        Some(self.0.getContig())
    }
    fn getStart(&self) -> i32 {
        self.0.getStart()
    }
    fn getEnd(&self) -> i32 {
        self.0.getEnd()
    }
}

pub struct PloidyRegions {
    ploidyRegions: Vec<SimpleCount>,
    ploidyRegionsOverlapDetector: OverlapDetector<i32>,
    allCustomPloidies: Vec<i32>,
}
impl Default for PloidyRegions {
    fn default() -> Self {
        Self {
            ploidyRegions: Vec::new(),
            ploidyRegionsOverlapDetector: OverlapDetector::new(0, 0),
            allCustomPloidies: Vec::new(),
        }
    }
}
impl PloidyRegions {
    /// For a local feature input already identified as BED by the engine.
    /// The CLI validates the entire feature source before constructing HC.
    pub fn fromBed(
        path: &str,
        tag: Option<&str>,
        dictionary: &SAMSequenceDictionary,
    ) -> HtsResult<Self> {
        let mut reader =
            AbstractFeatureReader::getFeatureReaderWithRequirement(path, BEDCodec::new(), false)
                .map_err(user)?;
        let mut counts = Vec::new();
        let result = (|| -> HtsResult<()> {
            checkIndex(path, tag, reader.hasIndex().map_err(user)?)?;
            let mut rows = reader.iterator().map_err(user)?;
            for row in rows.by_ref() {
                counts.push(SimpleCount::fromNamedFeature(&row.map_err(user)?)?);
            }
            rows.close();
            Ok(())
        })();
        let closed = reader.close();
        result?;
        closed.map_err(user)?;
        Self::new(counts, dictionary)
    }

    pub fn new(
        ploidyRegions: Vec<SimpleCount>,
        dictionary: &SAMSequenceDictionary,
    ) -> HtsResult<Self> {
        // Parse all feature names before checking endpoints. An invalid name
        // further down the file takes priority over a missing contig.
        for region in &ploidyRegions {
            if !dictionary
                .getSequence(region.getContig())
                .is_some_and(|seq| region.getEnd() <= seq.getSequenceLength())
            {
                return Err(user(format!("Invalid region provided for --ploidy-regions at {}. Contig name or endpoint doesn't match read sequence dictionary.",region.getInterval())));
            }
        }
        let mut ploidyRegionsOverlapDetector = OverlapDetector::new(0, 0);
        let mut allCustomPloidies = Vec::new();
        let mut seen = HashSet::new();
        for r in &ploidyRegions {
            // Only the maximum count is observed. Equal counts in the
            // overlap set may collapse, while the full input list is kept.
            ploidyRegionsOverlapDetector
                .addLhs(r.getCount(), &Span(r.getInterval()))
                .map_err(|e| Failure(3, e))?;
            if seen.insert(r.getCount()) {
                allCustomPloidies.push(r.getCount());
            }
        }
        Ok(Self {
            ploidyRegions,
            ploidyRegionsOverlapDetector,
            allCustomPloidies,
        })
    }

    pub fn ploidyRegions(&self) -> &[SimpleCount] {
        &self.ploidyRegions
    }
    pub fn allCustomPloidies(&self) -> &[i32] {
        &self.allCustomPloidies
    }

    pub fn getPloidyToUseAtThisSite(&self, region: &SimpleInterval) -> i32 {
        if self.ploidyRegions.is_empty() {
            return -1;
        }
        self.ploidyRegionsOverlapDetector
            .getOverlaps(&Span(region))
            .into_iter()
            .max()
            .unwrap_or(-1)
    }

    /// Resolve the ploidy used by the homogeneous genotyper, not the
    /// larger minimum used in active-region discovery.
    pub fn samplePloidyForRegion(
        &self,
        region: &SimpleInterval,
        defaultPloidy: i32,
    ) -> HtsResult<i32> {
        let ploidy = match self.getPloidyToUseAtThisSite(region) {
            -1 => defaultPloidy,
            current => current,
        };
        if ploidy <= 0 {
            return Err(crate::genotyping_data::sampleError(
                crate::sample_list::illegal("does not support negative ploidy"),
            ));
        }
        Ok(ploidy)
    }

    /// Active-region genotypers are keyed by the original ploidy even when
    /// their internal discovery model has a higher minimum.
    pub fn getLocalActiveGenotyper<'a, T>(
        &self,
        region: &SimpleInterval,
        defaultActiveRegionEvaluationGenotyperEngine: &'a T,
        ploidyToActiveEvaluationGenotyper: &'a HashMap<i32, T>,
    ) -> Option<&'a T> {
        match self.getPloidyToUseAtThisSite(region) {
            -1 => Some(defaultActiveRegionEvaluationGenotyperEngine),
            p => ploidyToActiveEvaluationGenotyper.get(&p),
        }
    }
    pub fn getLocalGenotypingEngine<'a, T>(
        &self,
        region: &SimpleInterval,
        defaultGenotypingEngine: &'a T,
        ploidyToGenotyperMap: &'a HashMap<i32, T>,
    ) -> Option<&'a T> {
        match self.getPloidyToUseAtThisSite(region) {
            -1 => Some(defaultGenotypingEngine),
            p => ploidyToGenotyperMap.get(&p),
        }
    }
}
