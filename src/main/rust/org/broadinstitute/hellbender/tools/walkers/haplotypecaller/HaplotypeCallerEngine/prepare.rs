//! HaplotypeCallerEngine.callRegion up to the first assembly or
//! reference-model call. The standard caller selects the local ploidy
//! engine before this stage. Feature queries cover the padded span.
#![allow(non_snake_case)]

use crate::{
    failure::{Failure, HtsResult},
    feature_data_source_native::variant_track::FeatureDataSource,
    feature_input::FeatureInput,
    variant_walker::native::user,
    gatk_variant_context_utils_native::splitVariantContextToEvents,
    genotype_assignment_method::GenotypeAssignmentMethod::BEST_MATCH_TO_ORIGINAL,
    haplotype_event_native::Event,
    queryname_sam::exception,
    read_walker_native::library::read_group,
    simple_interval::SimpleInterval,
};
use ruhtsjdk::htsjdk::{
    samtools::{SAMFileHeader, SAMRecord, SAMSequenceDictionary},
    variant::{variantcontext::VariantContext, vcf::{VCFHeader, VCFReader}},
};
use std::borrow::Borrow;

pub struct SampleSelection<'a> {
    pub samplesList: Vec<&'a str>,
    /// The Java engine clears this option for a single-sample header.
    pub sampleNameToUse: Option<&'a str>,
}

pub fn initializeSamples<'a>(
    readsHeader: &'a SAMFileHeader,
    sampleNameToUse: Option<&str>,
) -> HtsResult<SampleSelection<'a>> {
    let mut samplesList: Vec<_> = readsHeader
        .getReadGroups()
        .iter()
        .filter_map(|g| g.getSample())
        .collect();
    samplesList.sort_unstable_by(|a, b| a.encode_utf16().cmp(b.encode_utf16()));
    samplesList.dedup();
    let target = match sampleNameToUse {
        Some(name) => {
            let sample = samplesList.iter().copied().find(|item|*item==name)
                .ok_or_else(||Failure(1,"org.broadinstitute.barclay.argparser.CommandLineException$BadArgumentValue: Argument --sample_name has a bad value: Specified name does not exist in input bam files".into()))?;
            if samplesList.len() == 1 {
                None
            } else {
                samplesList.clear();
                samplesList.push(sample);
                Some(sample)
            }
        }
        None => None,
    };
    Ok(SampleSelection {
        samplesList,
        sampleNameToUse: target,
    })
}

pub fn removeReadsFromAllSamplesExcept<R: Borrow<SAMRecord>>(
    targetSample: &str,
    reads: &mut Vec<R>,
    readsHeader: &SAMFileHeader,
) -> HtsResult<()> {
    // GATK populates the entire rejection set before touching the region.
    // Since equal records agree on RG, a per-position decision is equivalent
    // without hashing read bases, qualities and auxiliary attributes.
    let mut keep = Vec::with_capacity(reads.len());
    for read in reads.iter() {
        let sample = readsHeader
            .getReadGroup(read_group(read.borrow())?)
            .and_then(|rg| rg.getSample())
            .ok_or_else(|| {
                exception(
                    "java.lang.NullPointerException",
                    concat!(
                        "Cannot invoke \"String.equals(Object)\" because the return value of ",
                        "\"org.broadinstitute.hellbender.utils.read.ReadUtils.getSampleName(",
                        "org.broadinstitute.hellbender.utils.read.GATKRead, ",
                        "htsjdk.samtools.SAMFileHeader)\" is null"
                    ),
                )
            })?;
        keep.push(sample == targetSample);
    }
    let mut keep = keep.into_iter();
    reads.retain(|_| keep.next().expect("one decision per original read"));
    Ok(())
}

/// Events from the padded span. Ordinary HC discards split events to the
/// left of the active span. Ramped HC keeps them, as well as right flanks.
pub(super) fn eventsForRegion<'a>(
    lowerBound: Option<i32>,
    features: impl IntoIterator<Item = &'a VariantContext>,
    forceCallFiltered: bool,
) -> HtsResult<Vec<Event>> {
    let mut givenAlleles = Vec::new();
    for vc in features {
        if forceCallFiltered || !vc.isFiltered() {
            let events = splitVariantContextToEvents(vc, false, BEST_MATCH_TO_ORIGINAL, false)?;
            givenAlleles.extend(
                events
                    .into_iter()
                    .filter(|event| lowerBound.is_none_or(|start| event.getStart() >= start)),
            );
        }
    }
    Ok(givenAlleles)
}

/// One shared cache for the locus and padded-region queries on each
/// distinct FeatureInput. Supplying the same tagged input for both
/// arguments must still use unfiltered priors and filtered forced alleles.
#[derive(Default)]
pub struct HaplotypeCallerFeatures {
    supportVariants: Option<Box<FeatureDataSource>>,
    alleles: ForcedAlleles,
}

#[derive(Default)]
enum ForcedAlleles {
    #[default]
    Absent,
    SupportVariants,
    Independent(Box<FeatureDataSource>),
}

impl HaplotypeCallerFeatures {
    // GATKTool.initializeFeatures uses FeatureDataSource's default lookahead.
    // This is independent of the padding on the assembly region.
    const LOOKAHEAD: i32 = 1_000;

    /// Local, indexed variants. Keep the original path and the parsed tag
    /// separate. The walker validates the returned headers' dictionaries.
    pub fn new<'a>(
        supportVariants: Option<&FeatureInput<'a>>,
        alleles: Option<&FeatureInput<'a>>,
    ) -> HtsResult<Self> {
        let mut features = Self::openSupportVariants(supportVariants)?;
        if let Err(error) = features.addAlleles(supportVariants, alleles) {
            let _ = features.close();
            return Err(error);
        }
        Ok(features)
    }

    pub(crate) fn openSupportVariants(
        supportVariants: Option<&FeatureInput<'_>>,
    ) -> HtsResult<Self> {
        Ok(Self {
            supportVariants: supportVariants.map(Self::open).transpose()?,
            alleles: ForcedAlleles::Absent,
        })
    }

    fn open(input: &FeatureInput<'_>) -> HtsResult<Box<FeatureDataSource>> {
        FeatureDataSource::new(input.getRawInputString(), input.getTag()).map(Box::new)
    }

    /// The local walker registers ploidy, dbSNP and comparison inputs
    /// between these fields. Defer opening the last reader until then.
    pub(crate) fn addAlleles<'a>(
        &mut self,
        supportVariants: Option<&FeatureInput<'a>>,
        alleles: Option<&FeatureInput<'a>>,
    ) -> HtsResult<()> {
        self.alleles = match alleles {
            None => ForcedAlleles::Absent,
            Some(input) if supportVariants == Some(input) => ForcedAlleles::SupportVariants,
            Some(input) => ForcedAlleles::Independent(Self::open(input)?),
        };
        Ok(())
    }

    pub fn variantHeaders(&self) -> impl Iterator<Item = &VCFHeader> {
        let additional = match &self.alleles {
            ForcedAlleles::Independent(source) => Some(source.reader.getFileHeader()),
            _ => None,
        };
        self.supportVariants.iter().map(|source| source.reader.getFileHeader()).chain(additional)
    }

    /// Unlike variantHeaders, these look up the dictionary in the index if
    /// the VCF has no contig lines. Other registered input fields occur
    /// between the two tracks in FeatureManager's insertion order.
    pub(crate) fn supportVariantsDictionary(&self) -> HtsResult<Option<SAMSequenceDictionary>> {
        match &self.supportVariants {
            Some(source) => source.getSequenceDictionary(),
            None => Ok(None),
        }
    }

    pub(crate) fn allelesDictionary(&self) -> HtsResult<Option<SAMSequenceDictionary>> {
        match &self.alleles {
            ForcedAlleles::Independent(source) => source.getSequenceDictionary(),
            ForcedAlleles::Absent | ForcedAlleles::SupportVariants => Ok(None),
        }
    }

    pub fn supportVariantsPresent(&self) -> bool {
        self.supportVariants.is_some()
    }

    /// HaplotypeCallerEngine.isActive checks any overlapping, eligible
    /// variant even when no read covers this locus. No event splitting here.
    pub fn hasActivityAlleles(
        &mut self,
        locus: &SimpleInterval,
        forceCallFiltered: bool,
    ) -> HtsResult<bool> {
        let source = match &mut self.alleles {
            ForcedAlleles::Absent => return Ok(false),
            ForcedAlleles::SupportVariants => self.supportVariants.as_mut().expect("shared input"),
            ForcedAlleles::Independent(source) => source,
        };
        let mut records = source.getValues(
            locus.getContig(), locus.getStart(), locus.getEnd(), Self::LOOKAHEAD,
        )?;
        Ok(records.any(|vc| forceCallFiltered || vc.isNotFiltered()))
    }

    pub fn close(self) -> HtsResult<()> {
        let close = |mut source: Box<FeatureDataSource>| source.reader.close().map_err(user);
        let support = self.supportVariants.map(close).transpose();
        let forced = match self.alleles {
            ForcedAlleles::Independent(source) => close(source),
            _ => Ok(()),
        };
        support?;
        forced
    }
}

/// None disables posterior calculation. Some(empty) still requests it,
/// even when the resource has no variants on this contig. The cache is
/// borrowed until this region (including its two flanks) has been emitted.
pub type SupportingVariants<'v> = Option<Vec<&'v VariantContext>>;

pub enum RegionDecision<P = Vec<VariantContext>> {
    NoCalls,
    ReferenceModelForNoVariation {
        VCpriors: P,
    },
    Assemble {
        VCpriors: P,
        givenAlleles: Vec<Event>,
    },
}

pub struct RegionPreparation<'a> {
    pub span: &'a SimpleInterval,
    pub isActive: bool,
    pub readsHeader: &'a SAMFileHeader,
    pub sampleNameToUse: Option<&'a str>,
    pub justDetermineActiveRegions: bool,
    pub forceCallFiltered: bool,
}

impl RegionPreparation<'_> {
    /// Supply lazy feature queries. A missing prior or alleles argument
    /// gives an empty vector without consulting a reader.
    pub fn prepareCallRegion<R: Borrow<SAMRecord>>(
        &self,
        reads: &mut Vec<R>,
        supportVariants: impl FnOnce() -> HtsResult<Vec<VariantContext>>,
        alleles: impl FnOnce() -> HtsResult<Vec<VariantContext>>,
    ) -> HtsResult<RegionDecision> {
        self.prepareWithBound(reads, supportVariants, alleles, Some(self.span.getStart()))
    }

    pub(crate) fn prepareWithBound<R: Borrow<SAMRecord>>(
        &self,
        reads: &mut Vec<R>,
        supportVariants: impl FnOnce() -> HtsResult<Vec<VariantContext>>,
        alleles: impl FnOnce() -> HtsResult<Vec<VariantContext>>,
        lowerBound: Option<i32>,
    ) -> HtsResult<RegionDecision> {
        self.prepareWithQueries(reads, supportVariants, |_| {
            eventsForRegion(lowerBound, &alleles()?, self.forceCallFiltered)
        })
    }

    /// An empty Spark FeatureContext never returns force-call alleles.
    /// Registering a panel still enables posterior calculation with an
    /// empty list of matching sites, including in inactive regions.
    pub(crate) fn prepareCallRegionWithEmptyFeatures<R: Borrow<SAMRecord>>(
        &self,
        reads: &mut Vec<R>,
        supportVariants: bool,
    ) -> HtsResult<RegionDecision<SupportingVariants<'static>>> {
        self.prepareWithQueries(reads, || Ok(supportVariants.then(Vec::new)), |_| Ok(Vec::new()))
    }

    /// The locus iterator has already advanced to its next region before
    /// dispatching callRegion. A leftward query here may refill the cache.
    /// Query priors first, even for inactive regions, then select reads
    /// before splitting any given alleles. Borrow the cached VCs directly.
    pub fn prepareCallRegionWithFeatures<'v, R: Borrow<SAMRecord>>(
        &self,
        reads: &mut Vec<R>,
        paddedSpan: &SimpleInterval,
        features: &'v mut HaplotypeCallerFeatures,
    ) -> HtsResult<RegionDecision<SupportingVariants<'v>>> {
        let contig = paddedSpan.getContig();
        let start = paddedSpan.getStart();
        let stop = paddedSpan.getEnd();
        let lower = Some(self.span.getStart());
        let lookahead = HaplotypeCallerFeatures::LOOKAHEAD;
        let HaplotypeCallerFeatures { supportVariants, alleles } = features;
        let supportVariants = supportVariants.as_deref_mut();
        self.prepareWithQueries(
            reads,
            move || -> HtsResult<SupportingVariants<'v>> {
                let Some(source) = supportVariants else { return Ok(None) };
                let records = source.getValues(contig, start, stop, lookahead)?;
                Ok(Some(records.collect()))
            },
            |priors| match alleles {
                ForcedAlleles::Absent => Ok(Vec::new()),
                ForcedAlleles::SupportVariants => eventsForRegion(
                    lower,
                    priors.as_deref().expect("shared input").iter().copied(),
                    self.forceCallFiltered,
                ),
                ForcedAlleles::Independent(source) => {
                    let records = source.getValues(contig, start, stop, lookahead)?;
                    eventsForRegion(lower, records, self.forceCallFiltered)
                }
            },
        )
    }

    fn prepareWithQueries<R: Borrow<SAMRecord>, P>(
        &self,
        reads: &mut Vec<R>,
        supportVariants: impl FnOnce() -> HtsResult<P>,
        alleles: impl FnOnce(&P) -> HtsResult<Vec<Event>>,
    ) -> HtsResult<RegionDecision<P>> {
        if self.justDetermineActiveRegions {
            return Ok(RegionDecision::NoCalls);
        }
        let VCpriors = supportVariants()?;
        if let Some(sample) = self.sampleNameToUse {
            removeReadsFromAllSamplesExcept(sample, reads, self.readsHeader)?;
        }
        if !self.isActive {
            return Ok(RegionDecision::ReferenceModelForNoVariation { VCpriors });
        }
        let givenAlleles = alleles(&VCpriors)?;
        if givenAlleles.is_empty() && reads.is_empty() {
            return Ok(RegionDecision::ReferenceModelForNoVariation { VCpriors });
        }
        Ok(RegionDecision::Assemble {
            VCpriors,
            givenAlleles,
        })
    }
}
