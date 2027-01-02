//! Somatic activity in the shared AssemblyRegionIterator. Query each track
//! only when the upstream activity decision reaches that branch.
use super::{
    ActivityContext, ActivityEvaluator, ActivityProfileState, HtsResult, M2ArgumentCollection,
    ReadPileup, SimpleInterval, VariantContext,
};
use crate::{
    assembly_region_evaluator::{AlignmentContext, AssemblyRegionEvaluator, FeatureContext},
    failure::Failure,
    feature_data_source_native::variant_track::FeatureDataSource,
    locus_read_native::LocusRead,
    mutect_stats_native::MutectStats,
    read_pileup::SampleRead,
    reference_context_native::ReferenceContext,
};
use std::path::Path;
type Read = LocusRead<'static, ()>;

pub const CALLABLE_SITES_NAME: &str = "callable";
#[derive(Default)]
pub struct SomaticFeatures {
    pub(crate) counts: Option<crate::f1r2_counts_collector_native::TumorCounts>,
    alleles: Option<FeatureDataSource>,
    germline: Option<FeatureDataSource>,
    panel: Option<FeatureDataSource>,
    trainingTruth: Option<FeatureDataSource>,
    testTruth: Option<FeatureDataSource>,
    forceCallFiltered: bool,
    singleSample: Option<String>,
}
fn overlapping(
    source: &mut Option<FeatureDataSource>,
    loc: &SimpleInterval,
) -> HtsResult<Vec<VariantContext>> {
    match source {
        None => Ok(Vec::new()),
        Some(t) => Ok(t
            .getValues(loc.getContig(), loc.getStart(), loc.getEnd(), 1000)?
            .cloned()
            .collect()),
    }
}
impl SomaticFeatures {
    pub fn new(
        args: &M2ArgumentCollection,
        samples: &[&str],
        alleles: Option<&str>,
        forceCallFiltered: bool,
    ) -> HtsResult<Self> {
        let open = |p: &str| FeatureDataSource::new(p, None);
        Ok(Self {
            counts: None,
            alleles: alleles.map(open).transpose()?,
            germline: args.germlineResource.as_deref().map(open).transpose()?,
            panel: args.pon.as_deref().map(open).transpose()?,
            trainingTruth: args
                .permutectTrainingTruth
                .as_deref()
                .map(open)
                .transpose()?,
            testTruth: args.permutectTestTruth.as_deref().map(open).transpose()?,
            forceCallFiltered,
            singleSample: (samples.len() == 1).then(|| samples[0].to_owned()),
        })
    }
    pub fn givenAlleles(&mut self, loc: &SimpleInterval) -> HtsResult<Vec<VariantContext>> {
        overlapping(&mut self.alleles, loc)
    }
    pub fn germlineResource(&mut self, loc: &SimpleInterval) -> HtsResult<Vec<VariantContext>> {
        overlapping(&mut self.germline, loc)
    }
    pub(crate) fn datasetTruth(
        &mut self,
        loc: &SimpleInterval,
    ) -> HtsResult<[Option<Vec<VariantContext>>; 2]> {
        let query = |track: &mut Option<FeatureDataSource>| {
            if track.is_some() {
                overlapping(track, loc).map(Some)
            } else {
                Ok(None)
            }
        };
        Ok([query(&mut self.trainingTruth)?, query(&mut self.testTruth)?])
    }
    pub fn panelOfNormals(&mut self, loc: &SimpleInterval) -> HtsResult<Vec<VariantContext>> {
        overlapping(&mut self.panel, loc)
    }
    fn forceCall(&mut self, loc: &SimpleInterval) -> HtsResult<bool> {
        let Some(t) = &mut self.alleles else {
            return Ok(false);
        };
        let mut records = t.getValues(loc.getContig(), loc.getStart(), loc.getEnd(), 1000)?;
        Ok(records.any(|vc| self.forceCallFiltered || !vc.isFiltered()))
    }
}
struct Locus<'a, 'f> {
    location: &'a SimpleInterval,
    reference: Option<&'f mut ReferenceContext>,
    features: &'a mut SomaticFeatures,
    args: &'a M2ArgumentCollection,
    germline: Vec<VariantContext>,
}
impl ActivityContext<Read> for Locus<'_, '_> {
    fn forceCall(&mut self) -> HtsResult<bool> {
        self.features.forceCall(self.location)
    }
    fn getBase(&mut self) -> HtsResult<u8> {
        let l = self.location;
        self.reference
            .as_deref_mut()
            .ok_or_else(|| Failure(3, "Missing activity reference".into()))?
            .getBaseForInterval(l.getContig(), l.getStart(), l.getEnd())
    }
    fn isNormalSample(&self, r: &Read) -> HtsResult<bool> {
        Ok(r.getSampleName()
            .or(self.features.singleSample.as_deref())
            .is_some_and(|n| self.args.isNormalSample(n)))
    }
    fn germlineResource(&mut self) -> HtsResult<&[VariantContext]> {
        self.germline = self.features.germlineResource(self.location)?;
        Ok(&self.germline)
    }
    fn inPanelOfNormals(&mut self) -> HtsResult<bool> {
        let Some(t) = &mut self.features.panel else {
            return Ok(false);
        };
        Ok(
            t.firstOverlapping(self.location.getContig(), self.location.getStart())?
                .is_some(),
        )
    }
    // The borrowed traversal is selected only without pileup detection. MZ
    // tagging requires ownership of the input records.
    fn addMismatchPercentageToReads(&mut self, _: &ReadPileup<Read>) -> HtsResult<()> {
        Ok(())
    }
    fn processF1R2(&mut self, tumor: &ReadPileup<Read>) -> HtsResult<()> {
        if let Some(counts) = &mut self.features.counts {
            let reference = self
                .reference
                .as_deref_mut()
                .ok_or_else(|| Failure(3, "Missing reference for F1R2 counts".into()))?;
            counts.process(
                tumor,
                reference,
                self.location.getContig(),
                self.location.getStart(),
                self.features.singleSample.as_deref(),
            )?;
        }
        Ok(())
    }
}
impl AssemblyRegionEvaluator<SomaticFeatures> for ActivityEvaluator<'_> {
    fn needsActivityReads(&self) -> bool {
        true
    }
    fn isActive(
        &mut self,
        pileup: AlignmentContext<'_>,
        reference: Option<&mut ReferenceContext>,
        features: FeatureContext<'_, SomaticFeatures>,
    ) -> HtsResult<ActivityProfileState> {
        let features = features
            .features
            .ok_or_else(|| Failure(3, "Missing Mutect2 feature context".into()))?;
        let mut ctx = Locus {
            location: pileup.interval,
            reference,
            features,
            args: self.mtac,
            germline: Vec::new(),
        };
        // LocusIteratorByState emits consecutive sample indices in stable
        // order. For one tumor and one normal the boundary identifies both
        // slices. Only build the normal CIGAR views if the score needs them.
        let rows = pileup.elements;
        if self.mtac.hasNormal() && ctx.features.singleSample.is_none() && !rows.is_empty() {
            let first = &rows[0];
            let last = &rows[rows.len() - 1];
            if first.sample.checked_add(1) == Some(last.sample) {
                let role = |row: &crate::locus_walker_context::PileupElement| {
                    row.read.as_ref()?.activity.as_deref()?.getSampleName()
                        .filter(|name| !name.is_empty())
                        .map(|name| self.mtac.isNormalSample(name))
                };
                if let (Some(a), Some(b)) = (role(first), role(last)) {
                    if a != b {
                        let boundary = rows.partition_point(|row| row.sample == first.sample);
                        let (left, right) = rows.split_at(boundary);
                        let (tumor, normal) = if a { (right, left) } else { (left, right) };
                        let interval = pileup.interval;
                        let tumor = AlignmentContext { interval, elements: tumor }.activityElements()?;
                        if ctx.forceCall()? {
                            return ActivityProfileState::new(interval.clone(), 1.);
                        }
                        let refBase = ctx.getBase()?;
                        let depth = rows.len() as i32;
                        if depth >= self.mtac.callableDepth {
                            self.callableSites = self.callableSites.wrapping_add(1);
                        }
                        return self.evaluateEvidence(
                            interval.clone(), refBase, depth, ReadPileup::new(&tumor), &mut ctx,
                            |_| AlignmentContext { interval, elements: normal }
                                .activityElements().map(std::borrow::Cow::Owned),
                        );
                    }
                }
            }
        }
        let elements = pileup.activityElements()?;
        ActivityEvaluator::isActive(
            self,
            pileup.interval.clone(),
            Some(&ReadPileup::new(&elements)),
            &mut ctx,
        )
    }
}
impl ActivityEvaluator<'_> {
    pub fn writeCallableSites(&self, output: &Path) -> HtsResult<()> {
        let statistic = MutectStats {
            statistic: CALLABLE_SITES_NAME.to_owned(),
            value: self.callableSites() as f64,
        };
        MutectStats::writeToFile(std::iter::once(&statistic), output)
    }
}

impl SomaticFeatures {
    pub(crate) fn sequenceDictionaries(
        &self,
    ) -> HtsResult<Vec<ruhtsjdk::htsjdk::samtools::SAMSequenceDictionary>> {
        let mut result = Vec::new();
        for track in [
            &self.alleles,
            &self.germline,
            &self.panel,
            &self.trainingTruth,
            &self.testTruth,
        ]
        .into_iter()
        .flatten()
        {
            if let Some(dict) = track.getSequenceDictionary()? {
                result.push(dict);
            }
        }
        Ok(result)
    }
    pub(crate) fn close(&mut self) -> HtsResult<()> {
        use ruhtsjdk::htsjdk::variant::vcf::VCFReader;
        let mut result = Ok(());
        for track in [
            &mut self.alleles,
            &mut self.germline,
            &mut self.panel,
            &mut self.trainingTruth,
            &mut self.testTruth,
        ]
        .into_iter()
        .flatten()
        {
            result = result.and(
                track
                    .reader
                    .close()
                    .map_err(crate::variant_walker::native::user),
            );
        }
        result
    }
}
