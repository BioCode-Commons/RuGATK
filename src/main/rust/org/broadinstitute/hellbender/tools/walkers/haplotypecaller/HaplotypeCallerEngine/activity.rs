//! Joint activity evaluation for HaplotypeCallerEngine.isActive. One
//! evaluator is retained for each locally selected detection ploidy.
use super::{
    activityState, failure, isActiveSingleSample, ActiveRegionArguments, ActivityProfileState,
    AlleleFrequencyCalculator, Failure, HtsResult, SimpleInterval,
};
use crate::{
    genotype_assignment_method::GenotypeAssignmentMethod,
    genotype_prior_calculator::GenotypePriorCalculator,
    genotyping_engine_native::{GenotypeProjection, GenotypingArguments, GenotypingEngine},
    math_utils_native::Log10Math,
    quality_utils::qualToProb,
};
use ruhtsjdk::htsjdk::variant::variantcontext::{
    Allele, GenotypeBuilder, GenotypesContext, VariantContext, VariantContextBuilder,
};

pub struct SampleLikelihoods<'a> {
    pub name: &'a str,
    pub genotypeLikelihoods: &'a [f64],
}

pub struct ActiveRegionEvaluationGenotyper {
    engine: GenotypingEngine,
    calculator: AlleleFrequencyCalculator,
    args: GenotypingArguments,
    assignment: Option<(GenotypeAssignmentMethod, bool)>,
    snpHeterozygosity: f64,
    indelHeterozygosity: f64,
    genotypePriors: Option<GenotypePriorCalculator>,
    alleles: [Allele; 2],
    pow10: fn(f64) -> f64,
}

impl ActiveRegionEvaluationGenotyper {
    pub fn new(
        active: &ActiveRegionArguments,
        snpHeterozygosity: f64,
        heterozygosityStandardDeviation: f64,
        indelHeterozygosity: f64,
        maxAlternateAlleles: i32,
        annotateDiscovered: bool,
        math: Log10Math,
    ) -> HtsResult<Self> {
        let calculator = AlleleFrequencyCalculator::makeCalculator(
            snpHeterozygosity,
            heterozygosityStandardDeviation,
            indelHeterozygosity,
            active.samplePloidy,
            math,
        );
        Ok(Self {
            engine: GenotypingEngine::new(
                active.outputMode,
                active.standardConfidenceForCalling,
                active.annotateAllSitesWithPLs,
            ),
            calculator,
            assignment: None,
            snpHeterozygosity,
            indelHeterozygosity,
            genotypePriors: None,
            args: GenotypingArguments {
                maxAlternateAlleles,
                doAlleleSpecificCalcs: false,
                annotateDiscovered,
            },
            alleles: [
                Allele::create("N", true).map_err(failure)?,
                Allele::create("<FAKE_ALT>", false).map_err(failure)?,
            ],
            pow10: math.pow10,
        })
    }

    /// HC copies genotype arguments into its active-region configuration.
    /// A caller without explicit HC arguments retains the minimal path.
    pub(crate) fn withGenotypeAssignment(
        mut self, method: GenotypeAssignmentMethod, usePosteriorProbabilitiesToCalculateQual: bool,
    ) -> Self {
        self.assignment = Some((method, usePosteriorProbabilitiesToCalculateQual));
        self
    }

    pub fn samplePloidy(&self) -> i32 {
        self.calculator.getPloidy()
    }

    /// Preserve splitContextBySampleName iteration order. A cohort with just
    /// one sample represented at this site still uses exact marginalization.
    pub fn isActiveMultipleSamples(
        &mut self,
        locus: SimpleInterval,
        samples: &[SampleLikelihoods<'_>],
        averageHQSoftClips: f64,
        warn: &mut impl FnMut(&str),
    ) -> HtsResult<(ActivityProfileState, Option<VariantContext>)> {
        if let [single] = samples {
            return Ok((
                isActiveSingleSample(
                    &self.calculator,
                    locus,
                    single.genotypeLikelihoods.to_vec(),
                    averageHQSoftClips,
                )?,
                None,
            ));
        }
        let mut genotypes =
            GenotypesContext::withCapacity(samples.len() as i32).map_err(failure)?;
        let mut builder = self.noCallBuilder()?;
        for sample in samples {
            let genotype = builder
                .nameOptional(Some(sample.name))
                .PLFromLog10(sample.genotypeLikelihoods)
                .make();
            genotypes.add(genotype).map_err(failure)?;
        }
        self.jointActivity(locus, genotypes, averageHQSoftClips, warn)
    }

    fn noCallBuilder(&self) -> HtsResult<GenotypeBuilder> {
        let ploidy = usize::try_from(self.samplePloidy()).map_err(|_| {
            Failure(
                3,
                format!(
                    "java.lang.ArrayIndexOutOfBoundsException: {}",
                    self.samplePloidy()
                ),
            )
        })?;
        Ok(GenotypeBuilder::withAlleles(
            "",
            vec![Allele::NO_CALL; ploidy],
        ))
    }

    fn jointActivity(
        &mut self,
        locus: SimpleInterval,
        genotypes: GenotypesContext,
        averageHQSoftClips: f64,
        warn: &mut impl FnMut(&str),
    ) -> HtsResult<(ActivityProfileState, Option<VariantContext>)> {
        let mut builder = VariantContextBuilder::withLocation(
            "HCisActive!",
            locus.getContig(),
            i64::from(locus.getStart()),
            i64::from(locus.getEnd()),
            self.alleles.clone(),
        );
        builder.genotypes(genotypes);
        let vc = builder.makeOwned().map_err(failure)?;
        let call = if let Some((genotypeAssignmentMethod, usePosteriorProbabilitiesToCalculateQual)) = self.assignment {
            // MinimalGenotypingEngine resolves HW priors at the first joint
            // locus. This evaluator has fixed heterozygosities and no STR
            // context, so the immutable prior table serves every joint site.
            if self.genotypePriors.is_none() {
                self.genotypePriors = Some(GenotypePriorCalculator::assumingHWFromArgs(
                    Some(self.snpHeterozygosity), self.indelHeterozygosity,
                )?);
            }
            let projection = GenotypeProjection {
                genotypeAssignmentMethod,
                genotypePriors: self.genotypePriors.as_ref(),
                usePosteriorProbabilitiesToCalculateQual,
            };
            self.engine.calculateGenotypesForActivity(
                &vc, &self.calculator, &self.args, projection, warn,
            )?
        } else {
            self.engine.calculateGenotypes(&vc, &self.calculator, &self.args, warn)?
        };
        let probability = match call.as_ref() {
            Some(vcOut) => qualToProb(vcOut.getPhredScaledQual(), self.pow10)?,
            None => 0.0,
        };
        // The original score uses the first input genotype's PLs, even
        // when joint calling excluded the alternate allele.
        let first = vc.getGenotypeByIndex(0).map_err(failure)?.ok_or_else(|| {
            Failure(
                3,
                "java.lang.IndexOutOfBoundsException: Index 0 out of bounds for length 0".into(),
            )
        })?;
        let likelihoods = first
            .getLikelihoods()
            .ok_or_else(|| Failure(3, "java.lang.NullPointerException".into()))?;
        let gts = likelihoods
            .getAsVector()
            .map_err(failure)?
            .expect("PL-derived genotype likelihoods");
        Ok((
            activityState(locus, probability, averageHQSoftClips, gts)?,
            call,
        ))
    }
}

impl ActiveRegionEvaluationGenotyper {
    /// Activity from the locus pileup. The caller has resolved forced
    /// alleles, selected this locus's active genotyper, and, if requested,
    /// recorded mismatch percentages on the input reads before clipping.
    /// The sample lookup on each read must use the merged reads header.
    #[allow(clippy::too_many_arguments)]
    pub fn isActive<
        R: crate::read_pileup::SampleRead + crate::pileup_element::PileupReadQualities + ?Sized,
    >(
        &mut self,
        referenceConfidenceModel: &mut super::RefVsAnyModel,
        locus: SimpleInterval,
        forcedAllele: bool,
        pileup: Option<&super::ReadPileup<R>>,
        assumedSingleSample: Option<&str>,
        refBase: u8,
        minBaseQualityScore: i8,
        activeRegionAltMultiplier: f64,
        warn: &mut impl FnMut(&str),
    ) -> Result<ActivityProfileState, super::ConfidenceError> {
        self.isActiveWithAnnotations(
            referenceConfidenceModel,
            locus,
            forcedAllele,
            pileup,
            assumedSingleSample,
            minBaseQualityScore,
            activeRegionAltMultiplier,
            warn,
            |_, _| Ok(refBase),
        )
    }

    /// Annotate each stratified pileup immediately before calculating its
    /// likelihoods. The underlying SAMRecords retain the MZ value between
    /// loci. A forced or empty locus never requests these annotations.
    #[allow(clippy::too_many_arguments)]
    pub fn isActiveWithPileupDetection(
        &mut self,
        referenceConfidenceModel: &mut super::RefVsAnyModel,
        locus: SimpleInterval,
        forcedAllele: bool,
        pileup: Option<&super::ReadPileup<crate::locus_read_native::LocusRead<'_>>>,
        assumedSingleSample: Option<&str>,
        refBase: u8,
        minBaseQualityScore: i8,
        activeRegionAltMultiplier: f64,
        warn: &mut impl FnMut(&str),
        mut referenceBases: impl FnMut(&ruhtsjdk::htsjdk::samtools::SAMRecord) -> HtsResult<Vec<u8>>,
    ) -> Result<ActivityProfileState, super::ConfidenceError> {
        self.isActiveWithAnnotations(
            referenceConfidenceModel,
            locus,
            forcedAllele,
            pileup,
            assumedSingleSample,
            minBaseQualityScore,
            activeRegionAltMultiplier,
            warn,
            |_, p| {
                for element in p.elements() {
                    element
                        .getRead()
                        .addMismatchPercentageToRead(&mut referenceBases)?;
                }
                Ok(refBase)
            },
        )
    }

    #[allow(clippy::too_many_arguments)]
    pub(super) fn isActiveWithAnnotations<
        R: crate::read_pileup::SampleRead + crate::pileup_element::PileupReadQualities + ?Sized,
    >(
        &mut self,
        referenceConfidenceModel: &mut super::RefVsAnyModel,
        locus: SimpleInterval,
        forcedAllele: bool,
        pileup: Option<&super::ReadPileup<R>>,
        assumedSingleSample: Option<&str>,
        minBaseQualityScore: i8,
        activeRegionAltMultiplier: f64,
        warn: &mut impl FnMut(&str),
        mut prepare: impl FnMut(&SimpleInterval, &super::ReadPileup<R>) -> HtsResult<u8>,
    ) -> Result<ActivityProfileState, super::ConfidenceError> {
        use super::{ConfidenceError, ReadPileup, RunningAverage};
        if forcedAllele {
            return ActivityProfileState::new(locus, 1.0).map_err(ConfidenceError::Failure);
        }
        let Some(pileup) = pileup.filter(|p| !p.elements().is_empty()) else {
            return ActivityProfileState::new(locus, 0.0).map_err(ConfidenceError::Failure);
        };
        if assumedSingleSample.is_some() {
            let refBase = prepare(&locus, pileup).map_err(ConfidenceError::Failure)?;
            return super::isActive(
                referenceConfidenceModel,
                &self.calculator,
                locus,
                false,
                Some(pileup),
                refBase,
                self.samplePloidy(),
                minBaseQualityScore,
                activeRegionAltMultiplier,
            );
        }
        let split = crate::alignment_context::splitContextBySampleName(pileup, None)
            .map_err(ConfidenceError::Failure)?;
        if let [single] = split.as_slice() {
            let p = ReadPileup::new(&single.elements);
            let refBase = prepare(&locus, &p).map_err(ConfidenceError::Failure)?;
            return super::isActive(
                referenceConfidenceModel,
                &self.calculator,
                locus,
                false,
                Some(&p),
                refBase,
                self.samplePloidy(),
                minBaseQualityScore,
                activeRegionAltMultiplier,
            );
        }
        let mut average = RunningAverage::default();
        let mut genotypes = GenotypesContext::withCapacity(split.len() as i32)
            .map_err(|e| ConfidenceError::Failure(failure(e)))?;
        let mut builder = self.noCallBuilder().map_err(ConfidenceError::Failure)?;
        for sample in &split {
            let p = ReadPileup::new(&sample.elements);
            let refBase = prepare(&locus, &p).map_err(ConfidenceError::Failure)?;
            let pls = referenceConfidenceModel.calcActivityPLs(
                self.samplePloidy(),
                &p,
                refBase,
                minBaseQualityScore,
                &mut average,
                activeRegionAltMultiplier,
            )?;
            let gt = builder
                .nameOptional(Some(sample.name))
                .PLFromSlice(&pls)
                .make();
            genotypes
                .add(gt)
                .map_err(|e| ConfidenceError::Failure(failure(e)))?;
        }
        self.jointActivity(locus, genotypes, average.mean(), warn)
            .map(|(activity, _)| activity)
            .map_err(ConfidenceError::Failure)
    }
}

impl super::ActiveGenotypers<ActiveRegionEvaluationGenotyper> {
    // Keep GATK's decision order. An overlapping forced allele wins even
    // at an uncovered locus, before an unavailable genotyper is dereferenced.
    pub(super) fn dispatchActivity(
        &mut self,
        ploidyRegions: &super::PloidyRegions,
        locus: SimpleInterval,
        forced: impl FnOnce() -> HtsResult<bool>,
        empty: bool,
        evaluate: impl FnOnce(
            &mut ActiveRegionEvaluationGenotyper,
            SimpleInterval,
        ) -> Result<ActivityProfileState, super::ConfidenceError>,
    ) -> Result<ActivityProfileState, super::ConfidenceError> {
        use super::ConfidenceError;
        let local = match ploidyRegions.getPloidyToUseAtThisSite(&locus) {
            -1 => Some(&mut self.defaultActiveRegionEvaluationGenotyperEngine),
            p => self.ploidyToActiveEvaluationGenotyper.get_mut(&p),
        };
        if forced().map_err(ConfidenceError::Failure)? {
            return ActivityProfileState::new(locus, 1.0).map_err(ConfidenceError::Failure);
        }
        if empty {
            return ActivityProfileState::new(locus, 0.0).map_err(ConfidenceError::Failure);
        }
        let local = local.ok_or_else(|| ConfidenceError::Failure(Failure(
            3, "java.lang.NullPointerException: Cannot invoke \"org.broadinstitute.hellbender.tools.walkers.genotyper.MinimalGenotypingEngine.getConfiguration()\" because \"localActiveGenotypingEngine\" is null".into()
        )))?;
        evaluate(local, locus)
    }

    /// The activity stage of HaplotypeCallerEngine.isActive. Select the
    /// local model by requested ploidy, then check feature overlaps before
    /// touching either the pileup or reference sequence. The caller supplies
    /// FeatureContext.getValues(alleles, ref), including filtered overlaps.
    #[allow(clippy::too_many_arguments)]
    pub fn isActive(
        &mut self,
        ploidyRegions: &super::PloidyRegions,
        referenceConfidenceModel: &mut super::RefVsAnyModel,
        reference: &mut crate::reference_context_native::ReferenceContext,
        locus: SimpleInterval,
        overlappingAlleles: Option<&[VariantContext]>,
        forceCallFiltered: bool,
        pileup: Option<&super::ReadPileup<crate::locus_read_native::LocusRead<'_>>>,
        assumedSingleSample: Option<&str>,
        minBaseQualityScore: i8,
        activeRegionAltMultiplier: f64,
        usePileupDetection: bool,
        warn: &mut impl FnMut(&str),
    ) -> Result<ActivityProfileState, super::ConfidenceError> {
        self.dispatchActivity(
            ploidyRegions,
            locus,
            || {
                Ok(overlappingAlleles
                    .is_some_and(|v| v.iter().any(|vc| forceCallFiltered || vc.isNotFiltered())))
            },
            pileup.is_none_or(|p| p.elements().is_empty()),
            |local, locus| {
                let mut base = None;
                local.isActiveWithAnnotations(
                    referenceConfidenceModel,
                    locus,
                    false,
                    pileup,
                    assumedSingleSample,
                    minBaseQualityScore,
                    activeRegionAltMultiplier,
                    warn,
                    |locus, sample| {
                        if usePileupDetection {
                            for element in sample.elements() {
                                element.getRead().addMismatchPercentageToRead(|read| {
                                    let end = read
                                        .getAlignmentEnd()
                                        .map_err(crate::queryname_sam::sam_error)?;
                                    Ok(reference
                                        .getBases(
                                            read.getReferenceName(),
                                            read.getAlignmentStart(),
                                            end,
                                        )?
                                        .into_owned())
                                })?;
                            }
                        }
                        // ReferenceContext.getBase() is invariant across samples, but
                        // read tags must be computed before the first lookup.
                        if let Some(b) = base {
                            return Ok(b);
                        }
                        let b = reference.getBaseForInterval(
                            locus.getContig(),
                            locus.getStart(),
                            locus.getEnd(),
                        )?;
                        base = Some(b);
                        Ok(b)
                    },
                )
            },
        )
    }
}
