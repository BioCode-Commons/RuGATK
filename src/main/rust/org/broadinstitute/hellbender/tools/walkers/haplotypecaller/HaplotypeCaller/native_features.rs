//! HaplotypeCaller comparison tracks and dbSNP annotations. The feature
//! manager owns the readers from input startup until tool shutdown.
#![allow(non_snake_case)]

use crate::{
    failure::HtsResult,
    feature_data_source_native::variant_track::FeatureDataSource,
    feature_input::native::FeatureInput,
    queryname_sam::exception,
    simple_interval::SimpleInterval,
    variant_annotator::VariantOverlapAnnotator,
};
use ruhtsjdk::htsjdk::{
    samtools::SAMSequenceDictionary,
    variant::{variantcontext::VariantContext, vcf::VCFMetadataLine},
};
use rupicard_barclay::argparser::command_line_argument_parser::ParsedArguments;

const DB: &str = "DB";
const DBSNP: &str = "dbsnp";
const COMPARISON: &str = "comparison";
// GATKTool.initializeFeatures uses FeatureDataSource.DEFAULT_QUERY_LOOKAHEAD_BASES.
const DEFAULT_QUERY_LOOKAHEAD_BASES: i32 = 1000;

#[derive(Default)]
pub(crate) struct CallerOverlaps<S = Option<FeatureDataSource>> {
    // The population track is owned by HaplotypeCallerFeatures. Keep its
    // overlap name and insertion order without opening another reader.
    annotator: Option<VariantOverlapAnnotator<S>>,
    reservedName: bool,
    dbHeaderPosition: Option<usize>,
}

impl CallerOverlaps {
    /// FeatureManager registers dbSNP before comparisons in Barclay field
    /// order. The overlap map instead inserts comparisons, then DB. A
    /// second insertion of an equal key preserves its original position.
    pub(crate) fn open(
        parsed: &ParsedArguments<'_>, supportVariants: Option<&FeatureInput<'_>>,
    ) -> HtsResult<Self> {
        Self::openTracks(parsed, supportVariants, None, |raw, tag| {
            FeatureDataSource::new(raw, tag).map(Some)
        })
    }

    // Keep the registration order shared. The local walker keeps its
    // queryable readers. Spark keeps only the ordered names for the header.
    fn openTracks<S: Default>(
        parsed: &ParsedArguments<'_>,
        supportVariants: Option<&FeatureInput<'_>>,
        alleles: Option<&FeatureInput<'_>>,
        mut open: impl FnMut(&str, Option<&str>) -> HtsResult<S>,
    ) -> HtsResult<CallerOverlaps<S>> {
        let mut descriptors = Vec::new();
        let mut tracks = Vec::new();
        let mut hasDB = false;
        let mut reservedName = false;
        let mut duplicateDB = None;
        for key in [DBSNP, COMPARISON] {
            for (raw, tag) in parsed.values(key).iter().zip(parsed.tags(key)) {
                if key == DBSNP && raw == "null" && tag.is_none() { continue; }
                let input = FeatureInput::from_argument(raw, tag.as_deref())?;
                if key == COMPARISON {
                    reservedName |= input.getTag() == Some(DB);
                    if let Some(index) = descriptors.iter().position(|previous| previous == &input) {
                        if hasDB && index == 0 && duplicateDB.is_none() {
                            duplicateDB = Some(tracks.len() - 1);
                        }
                        continue;
                    }
                }
                let source = if supportVariants == Some(&input) {
                    S::default()
                } else {
                    open(raw, input.getTag())?
                };
                let name = if key == DBSNP {
                    hasDB = true;
                    DB.to_owned()
                } else {
                    input.getName()?.ok_or("Missing comparison track name")?.into_owned()
                };
                tracks.push((name, source));
                descriptors.push(input);
            }
        }
        // The final Spark track has no header name. Reuse the already
        // bound descriptors when --alleles is also an overlap resource.
        if let Some(input) = alleles {
            if supportVariants != Some(input) && !descriptors.iter().any(|prior| prior == input) {
                let _ = open(input.getRawInputString(), input.getTag())?;
            }
        }
        if tracks.is_empty() { return Ok(CallerOverlaps::default()); }
        let dbHeaderPosition = hasDB.then(|| duplicateDB.unwrap_or(tracks.len() - 1));
        Ok(CallerOverlaps {
            annotator: Some(VariantOverlapAnnotator::fromTracks(tracks)),
            reservedName,
            dbHeaderPosition,
        })
    }

    /// The static Spark caller gives FindAssemblyRegionsSpark a null
    /// FeatureManager for both sharding modes. Therefore no records reach
    /// the overlap annotator or the force-call filter.
    pub(crate) fn openSparkHeaders(
        parsed: &ParsedArguments<'_>,
        supportVariants: Option<&FeatureInput<'_>>,
        alleles: Option<&FeatureInput<'_>>,
        check: impl FnMut(&str, Option<&str>) -> HtsResult<()>,
    ) -> HtsResult<Option<Box<CallerOverlaps<()>>>> {
        let headers = Self::openTracks(parsed, supportVariants, alleles, check)?;
        Ok(headers.annotator.is_some().then(|| Box::new(headers)))
    }

    /// Called only when another FeatureInput may share a registered source.
    /// Comparing the raw file first avoids parsing unrelated paths or tags.
    pub(super) fn containsInput(
        parsed: &ParsedArguments<'_>, input: &FeatureInput<'_>,
    ) -> HtsResult<bool> {
        for key in [DBSNP, COMPARISON] {
            for (raw, tag) in parsed.values(key).iter().zip(parsed.tags(key)) {
                if raw != input.getRawInputString() || (key == DBSNP && raw == "null" && tag.is_none()) {
                    continue;
                }
                if &FeatureInput::from_argument(raw, tag.as_deref())? == input {
                    return Ok(true);
                }
            }
        }
        Ok(false)
    }

    pub(crate) fn getAllSequenceDictionaries(&self) -> HtsResult<Vec<SAMSequenceDictionary>> {
        let mut dictionaries = Vec::new();
        if let Some(annotator) = &self.annotator {
            for source in annotator.sources() {
                if let Some(dict) = source.getSequenceDictionary()? {
                    dictionaries.push(dict);
                }
            }
        }
        Ok(dictionaries)
    }
}

impl<S> CallerOverlaps<S> {
    /// VariantAnnotatorEngine rejects a comparison named DB after the
    /// source, interval and dictionary checks, even when dbSNP is absent.
    pub(crate) fn initializeOverlapAnnotator(&self) -> HtsResult<()> {
        if self.reservedName {
            return Err(exception("org.broadinstitute.hellbender.exceptions.GATKException",
                "The map of overlaps must not contain DB"));
        }
        Ok(())
    }

    pub(crate) fn getOverlapNames(&self, lines: &mut Vec<VCFMetadataLine>) -> HtsResult<()> {
        if let Some(annotator) = &self.annotator {
            let start = lines.len();
            annotator.getOverlapNames(lines)?;
            if let Some(position) = self.dbHeaderPosition {
                lines[start..=start + position].rotate_left(1);
            }
        }
        Ok(())
    }
}

impl CallerOverlaps {
    pub(crate) fn isEmpty(&self) -> bool { self.annotator.is_none() }

    pub(crate) fn annotateOverlaps(
        &mut self, paddedSpan: &SimpleInterval, vc: VariantContext,
        priors: Option<&[&VariantContext]>,
    ) -> HtsResult<VariantContext> {
        match &mut self.annotator {
            None => Ok(vc),
            Some(annotator) => {
                annotator.annotateInContext(vc, paddedSpan, DEFAULT_QUERY_LOOKAHEAD_BASES, priors)
            }
        }
    }

    pub(crate) fn close(&mut self) -> HtsResult<()> {
        if let Some(annotator) = &mut self.annotator {
            annotator.close()?;
        }
        Ok(())
    }
}
