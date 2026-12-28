//! HaplotypeCaller and GenotypeGVCFs share the per-site genotyping calculation.
//! Preserve the original site coordinates even if the AF input was subset.
#![allow(non_snake_case)]

#[path = "attributes.rs"]
mod attributes;
#[cfg(feature = "jvm-free")]
#[path = "posterior.rs"]
mod posterior;
#[cfg(feature = "jvm-free")]
pub use posterior::{phredNoVariantPosteriorProbability, posteriorQualUpdate};

use crate::{
    af_calculation_result_native::AFCalculationResult,
    allele_frequency_calculator_native::AlleleFrequencyCalculator,
    allele_subsetting_utils::native::{calculateMostLikelyAlleles, subsetAlleles},
    failure::{Failure, HtsResult},
    gatk_variant_context_utils_native::subsetToRefOnly,
    gatk_vcf_constants::LOW_QUAL_FILTER_NAME,
    genotype_assignment_method::GenotypeAssignmentMethod,
    output_mode::OutputMode,
    simple_interval::SimpleInterval,
};
use ruhtsjdk::htsjdk::variant::variantcontext::{
    Allele, GenotypeLikelihoods, GenotypesContext, VariantContext, VariantContextBuilder,
};
use std::{cmp::Ordering, collections::BinaryHeap};

const TOO_LONG_PL: i32 = 100_000;

/// GenotypeGVCFsEngine.createMinimalArgs selects PREFER_PLS for both
/// genotypers, regardless of the argument collection's initial default.
#[derive(Debug, Clone, Copy, PartialEq, Eq)]
pub struct GenotypingArguments {
    pub maxAlternateAlleles: i32,
    pub doAlleleSpecificCalcs: bool,
    pub annotateDiscovered: bool,
}

/// Inputs specific to HaplotypeCaller at a single site, after the caller
/// has resolved its genotype prior calculator and reference confidence mode.
#[cfg(feature = "jvm-free")]
pub struct HaplotypeCallerSite<'a> {
    pub givenAlleles: &'a [crate::haplotype_event_native::Event],
    pub referenceConfidenceMode: crate::reference_confidence_mode::ReferenceConfidenceMode,
    pub genotypeAssignmentMethod: GenotypeAssignmentMethod,
    pub genotypePriors: Option<&'a crate::genotype_prior_calculator::GenotypePriorCalculator>,
    pub usePosteriorProbabilitiesToCalculateQual: bool,
}

/// Activity evaluation uses MinimalGenotypingEngine's site-selection
/// policy and source, but copies the HC genotype arguments. GenotypeGVCFs
/// instead fixes its minimal arguments to PREFER_PLS.
#[cfg(feature = "jvm-free")]
pub(crate) struct GenotypeProjection<'a> {
    pub genotypeAssignmentMethod: GenotypeAssignmentMethod,
    pub genotypePriors: Option<&'a crate::genotype_prior_calculator::GenotypePriorCalculator>,
    pub usePosteriorProbabilitiesToCalculateQual: bool,
}

#[cfg(feature = "jvm-free")]
enum Caller<'a> {
    Minimal,
    Activity(GenotypeProjection<'a>),
    Haplotype(&'a HaplotypeCallerSite<'a>),
}

fn error(e: impl ToString) -> Failure {
    Failure(3, e.to_string())
}

struct Deletion(SimpleInterval);

impl PartialEq for Deletion {
    fn eq(&self, other: &Self) -> bool {
        self.0.getEnd() == other.0.getEnd()
    }
}
impl Eq for Deletion {}
impl Ord for Deletion {
    fn cmp(&self, other: &Self) -> Ordering {
        other.0.getEnd().cmp(&self.0.getEnd())
    }
}
impl PartialOrd for Deletion {
    fn partial_cmp(&self, other: &Self) -> Option<Ordering> {
        Some(self.cmp(other))
    }
}

pub struct OutputAlleleSubset<'a> {
    pub alleles: Vec<&'a Allele>,
    pub mleCounts: Vec<i32>,
    pub siteIsMonomorphic: bool,
}

/// The initial QUAL and LowQual decisions, before optional posterior updates.
pub struct SiteDecision<'a> {
    pub outputAlternativeAlleles: OutputAlleleSubset<'a>,
    pub log10Confidence: f64,
    pub phredScaledConfidence: f64,
    pub passesCallThreshold: bool,
    pub emit: bool,
}

pub struct GenotypingEngine {
    outputMode: OutputMode,
    standardConfidenceForCalling: f64,
    annotateAllSitesWithPLs: bool,
    upstreamDeletionsLoc: BinaryHeap<Deletion>,
    warnedLongPL: bool,
}

impl GenotypingEngine {
    pub fn new(
        outputMode: OutputMode,
        standardConfidenceForCalling: f64,
        annotateAllSitesWithPLs: bool,
    ) -> Self {
        Self {
            outputMode,
            standardConfidenceForCalling,
            annotateAllSitesWithPLs,
            upstreamDeletionsLoc: BinaryHeap::new(),
            warnedLongPL: false,
        }
    }

    pub fn cannotBeGenotyped(
        &self,
        vc: &VariantContext,
        warn: &mut impl FnMut(&str),
    ) -> HtsResult<bool> {
        const MAX: i32 = GenotypeLikelihoods::MAX_DIPLOID_ALT_ALLELES_THAT_CAN_BE_GENOTYPED;
        if vc.getNAlleles() > MAX {
            warn(&format!("Attempting to genotype more than {MAX} alleles. Site will be skipped at location {}:{}",
                vc.getContig(), vc.getStart()));
            return Ok(true);
        }
        // Combine allMatch and anyMatch while retaining the early failure on
        // a called, non-reference sample with no PL.
        let mut any = false;
        for g in vc.getGenotypes().iterator().map_err(error)? {
            if g.hasLikelihoods() {
                any = true;
            } else if !(g.isNoCall() || g.isHomRef()) {
                any = false;
                break;
            }
        }
        if !any {
            warn(&format!("Some genotypes contained insufficient data to recalculate site and allele qualities. Site will be skipped at location {}:{}",
                vc.getContig(), vc.getStart()));
        }
        Ok(!any)
    }

    fn project(
        vc: &VariantContext,
        defaultPloidy: i32,
        alleles: &[Allele],
        method: GenotypeAssignmentMethod,
    ) -> HtsResult<GenotypesContext> {
        if alleles.len() == 1 {
            // The empty-context case is excluded by cannotBeGenotyped.
            return subsetToRefOnly(vc, defaultPloidy)?.ok_or_else(|| {
                error("java.lang.IllegalStateException: no genotypes at a callable site")
            });
        }
        subsetAlleles(
            vc.getGenotypes(),
            defaultPloidy,
            vc.getAlleles(),
            alleles,
            method,
        )
    }

    /// The MinimalGenotypingEngine path used by GenotypeGVCFs, with no
    /// externally supplied alleles. The same engine must see sites in order.
    pub fn calculateGenotypes(
        &mut self,
        vc: &VariantContext,
        calculator: &AlleleFrequencyCalculator,
        args: &GenotypingArguments,
        warn: &mut impl FnMut(&str),
    ) -> HtsResult<Option<VariantContext>> {
        self.calculateGenotypesForCaller(
            vc,
            calculator,
            args,
            warn,
            #[cfg(feature = "jvm-free")]
            Caller::Minimal,
        )
    }

    #[cfg(feature = "jvm-free")]
    pub(crate) fn calculateGenotypesForActivity(
        &mut self,
        vc: &VariantContext,
        calculator: &AlleleFrequencyCalculator,
        args: &GenotypingArguments,
        projection: GenotypeProjection<'_>,
        warn: &mut impl FnMut(&str),
    ) -> HtsResult<Option<VariantContext>> {
        self.calculateGenotypesForCaller(vc, calculator, args, warn, Caller::Activity(projection))
    }

    #[cfg(feature = "jvm-free")]
    pub fn calculateGenotypesForHaplotypeCaller(
        &mut self,
        vc: &VariantContext,
        calculator: &AlleleFrequencyCalculator,
        args: &GenotypingArguments,
        site: &HaplotypeCallerSite<'_>,
        warn: &mut impl FnMut(&str),
    ) -> HtsResult<Option<VariantContext>> {
        self.calculateGenotypesForCaller(vc, calculator, args, warn, Caller::Haplotype(site))
    }

    fn calculateGenotypesForCaller(
        &mut self,
        vc: &VariantContext,
        calculator: &AlleleFrequencyCalculator,
        args: &GenotypingArguments,
        warn: &mut impl FnMut(&str),
        #[cfg(feature = "jvm-free")] caller: Caller<'_>,
    ) -> HtsResult<Option<VariantContext>> {
        if self.cannotBeGenotyped(vc, warn)? || vc.getNSamples() == 0 {
            return Ok(None);
        }
        let defaultPloidy = calculator.getPloidy();
        let reduced;
        let input = if args.maxAlternateAlleles < vc.getNAlleles() - 1 {
            let keep =
                calculateMostLikelyAlleles(vc, defaultPloidy, args.maxAlternateAlleles, false)?;
            let genotypes = Self::project(
                vc,
                defaultPloidy,
                &keep,
                GenotypeAssignmentMethod::BEST_MATCH_TO_ORIGINAL,
            )?;
            let mut builder = VariantContextBuilder::fromVariant(vc);
            builder.alleles(keep.into_owned()).genotypes(genotypes);
            reduced = builder.makeOwned().map_err(error)?;
            &reduced
        } else {
            vc
        };
        let maxPloidy = input.getMaxPloidy(defaultPloidy).map_err(error)?;
        let maxPLLength =
            GenotypeLikelihoods::numLikelihoods(input.getNAlleles(), maxPloidy).map_err(error)?;
        if maxPLLength >= TOO_LONG_PL && !self.warnedLongPL {
            self.warnedLongPL = true;
            warn(&format!("Length of PL arrays for this VC(position:{}, alleles:{}, ploidy:{maxPloidy}) is likely to reach {maxPLLength}, so processing may take a long time.",
                input.getStart(), input.getNAlleles()));
        }
        let af = calculator.calculate(input)?;
        #[cfg(feature = "jvm-free")]
        let (decision, source) = if let Caller::Haplotype(site) = &caller {
            (
                self.decideSiteForHaplotypeCaller(
                    &af,
                    vc,
                    site.givenAlleles,
                    site.referenceConfidenceMode,
                )?,
                "HC_call",
            )
        } else {
            (
                self.decideSite(&af, vc.getContig(), vc.getStart())?,
                "UG_call",
            )
        };
        #[cfg(not(feature = "jvm-free"))]
        let (decision, source) = (
            self.decideSite(&af, vc.getContig(), vc.getStart())?,
            "UG_call",
        );
        if !decision.emit {
            return Ok(None);
        }
        let subset = decision.outputAlternativeAlleles;
        let mut alleles = Vec::with_capacity(1 + subset.alleles.len());
        alleles.push(vc.getReference().clone());
        alleles.extend(subset.alleles.into_iter().cloned());
        let mut builder = VariantContextBuilder::new();
        builder
            .source(source)
            .loc(
                vc.getContig(),
                i64::from(vc.getStart()),
                i64::from(vc.getEnd()),
            )
            .log10PError(decision.log10Confidence);
        if !decision.passesCallThreshold {
            builder.filter(LOW_QUAL_FILTER_NAME).map_err(error)?;
        }
        // Project from the original VC, including when AF estimation reduced
        // its input. GenotypeGVCFs uses PREFER_PLS, which removes GP.
        let minimal = || {
            Self::project(
                vc,
                defaultPloidy,
                &alleles,
                GenotypeAssignmentMethod::PREFER_PLS,
            )
        };
        #[cfg(feature = "jvm-free")]
        let projection = match caller {
            Caller::Minimal => None,
            Caller::Activity(projection) => Some(projection),
            Caller::Haplotype(site) => Some(GenotypeProjection {
                genotypeAssignmentMethod: site.genotypeAssignmentMethod,
                genotypePriors: site.genotypePriors,
                usePosteriorProbabilitiesToCalculateQual: site.usePosteriorProbabilitiesToCalculateQual,
            }),
        };
        #[cfg(feature = "jvm-free")]
        let genotypes = if let Some(site) = projection {
            let genotypes = if alleles.len() == 1 {
                Self::project(vc, defaultPloidy, &alleles, site.genotypeAssignmentMethod)?
            } else {
                crate::allele_subsetting_utils::native::subsetAllelesWithPriors(
                    vc.getGenotypes(),
                    defaultPloidy,
                    vc.getAlleles(),
                    &alleles,
                    site.genotypePriors,
                    site.genotypeAssignmentMethod,
                )?
            };
            if site.usePosteriorProbabilitiesToCalculateQual {
                if let Some(update) = posteriorQualUpdate(
                    &alleles,
                    &genotypes,
                    subset.siteIsMonomorphic,
                    self.annotateAllSitesWithPLs,
                )? {
                    builder.log10PError(update);
                }
            }
            genotypes
        } else {
            minimal()?
        };
        #[cfg(not(feature = "jvm-free"))]
        let genotypes = minimal()?;
        attributes::composeCallAttributes(
            &mut builder,
            vc,
            subset.mleCounts,
            &af,
            &alleles,
            &genotypes,
            args.doAlleleSpecificCalcs,
            args.annotateDiscovered,
        )?;
        builder.alleles(alleles).genotypes(genotypes);
        builder.makeOwned().map(Some).map_err(error)
    }

    pub fn emitAllActiveSites(&self) -> bool {
        self.outputMode == OutputMode::EMIT_ALL_ACTIVE_SITES
    }

    pub fn passesCallThreshold(&self, conf: f64) -> bool {
        conf >= self.standardConfidenceForCalling
    }

    pub fn passesEmitThreshold(&self, conf: f64, bestGuessIsRef: bool) -> bool {
        (self.outputMode == OutputMode::EMIT_ALL_CONFIDENT_SITES || !bestGuessIsRef)
            && self.passesCallThreshold(conf)
    }

    pub fn clearUpstreamDeletionsLoc(&mut self) {
        self.upstreamDeletionsLoc.clear();
    }

    pub fn isVcCoveredByDeletion(&self, contig: &str, start: i32) -> bool {
        self.upstreamDeletionsLoc.iter().any(|Deletion(loc)| {
            loc.getContig() == contig && loc.getStart() < start && start <= loc.getEnd()
        })
    }

    fn recordDeletions(
        &mut self,
        contig: &str,
        start: i32,
        reference: &Allele,
        emitted: &[&Allele],
    ) -> HtsResult<()> {
        while let Some(Deletion(top)) = self.upstreamDeletionsLoc.peek() {
            if top.getContig() == contig && top.getEnd() >= start {
                break;
            }
            self.upstreamDeletionsLoc.pop();
        }
        for alt in emitted {
            let deletionSize = reference.length().wrapping_sub(alt.length());
            if deletionSize > 0 {
                let interval =
                    SimpleInterval::new(Some(contig), start, start.wrapping_add(deletionSize))
                        .map_err(|e| Failure(3, e.to_string()))?;
                self.upstreamDeletionsLoc.push(Deletion(interval));
            }
        }
        Ok(())
    }

    pub fn calculateOutputAlleleSubset<'a>(
        &self,
        result: &AFCalculationResult<'a>,
        contig: &str,
        start: i32,
    ) -> HtsResult<OutputAlleleSubset<'a>> {
        self.calculateOutputAlleleSubsetWithPolicy(result, contig, start, |_| {
            self.annotateAllSitesWithPLs
        })
    }

    fn calculateOutputAlleleSubsetWithPolicy<'a>(
        &self,
        result: &AFCalculationResult<'a>,
        contig: &str,
        start: i32,
        keep: impl Fn(&Allele) -> bool,
    ) -> HtsResult<OutputAlleleSubset<'a>> {
        let alts = &result.getAllelesUsedInGenotyping()[1..];
        let mut subset = OutputAlleleSubset {
            alleles: Vec::new(),
            mleCounts: Vec::new(),
            siteIsMonomorphic: true,
        };
        for (i, allele) in alts.iter().enumerate() {
            let plausible = result.passesThresholdAt(i, self.standardConfidenceForCalling)?;
            let spanning = *allele == Allele::SPAN_DEL || allele.getDisplayBases() == b"<*:DEL>";
            if spanning && !self.isVcCoveredByDeletion(contig, start) {
                continue;
            }
            subset.siteIsMonomorphic &= !plausible;
            let loneNonRef = alts.len() == 1 && *allele == Allele::NON_REF_ALLELE;
            if plausible || keep(allele) || loneNonRef {
                subset.alleles.push(allele);
                subset.mleCounts.push(result.getAlleleCountsOfMLE()[i]);
            }
        }
        Ok(subset)
    }

    /// Apply the emission gates in calculateGenotypes. An emitted deletion
    /// affects subsequent sites even if a later writer filter drops this call.
    pub fn decideSite<'a>(
        &mut self,
        result: &AFCalculationResult<'a>,
        contig: &str,
        start: i32,
    ) -> HtsResult<SiteDecision<'a>> {
        let subset = self.calculateOutputAlleleSubset(result, contig, start)?;
        self.applyEmissionGates(
            result,
            contig,
            start,
            &result.getAllelesUsedInGenotyping()[0],
            subset,
            false,
        )
    }

    /// HaplotypeCaller uses its own forceKeepAllele policy. The original
    /// site is needed even when the AF calculation used a reduced allele set.
    #[cfg(feature = "jvm-free")]
    pub fn decideSiteForHaplotypeCaller<'a>(
        &mut self,
        result: &AFCalculationResult<'a>,
        vc: &VariantContext,
        givenAlleles: &[crate::haplotype_event_native::Event],
        referenceConfidenceMode: crate::reference_confidence_mode::ReferenceConfidenceMode,
    ) -> HtsResult<SiteDecision<'a>> {
        use crate::{
            assembly_based_caller_utils_native::allelesConsistentWithGivenAlleles,
            haplotype_caller_genotyping_engine_native::forceKeepAllele,
        };
        let forcedAlleles = allelesConsistentWithGivenAlleles(givenAlleles, vc);
        let subset = self.calculateOutputAlleleSubsetWithPolicy(
            result,
            vc.getContig(),
            vc.getStart(),
            |allele| {
                forceKeepAllele(allele, referenceConfidenceMode) || forcedAlleles.contains(allele)
            },
        )?;
        self.applyEmissionGates(
            result,
            vc.getContig(),
            vc.getStart(),
            vc.getReference(),
            subset,
            !forcedAlleles.is_empty(),
        )
    }

    fn applyEmissionGates<'a>(
        &mut self,
        result: &AFCalculationResult<'a>,
        contig: &str,
        start: i32,
        reference: &Allele,
        subset: OutputAlleleSubset<'a>,
        forced: bool,
    ) -> HtsResult<SiteDecision<'a>> {
        let log10Confidence = if !subset.siteIsMonomorphic || self.annotateAllSitesWithPLs {
            result.log10ProbOnlyRefAlleleExists()
        } else {
            result.log10ProbVariantPresent()
        } + 0.0;
        let phredScaledConfidence = -10.0 * log10Confidence + 0.0;
        let alleles = &subset.alleles;
        let nonRefFirst = alleles
            .first()
            .is_some_and(|a| **a == Allele::NON_REF_ALLELE);
        let onlySpan = alleles.len() == 1 && *alleles[0] == Allele::SPAN_DEL;
        let emit = self.emitAllActiveSites()
            || (!onlySpan
                && (self.passesEmitThreshold(phredScaledConfidence, subset.siteIsMonomorphic)
                    || nonRefFirst
                    || forced));
        if emit {
            self.recordDeletions(contig, start, reference, alleles)?;
        }
        Ok(SiteDecision {
            outputAlternativeAlleles: subset,
            log10Confidence,
            phredScaledConfidence,
            passesCallThreshold: self.passesCallThreshold(phredScaledConfidence),
            emit,
        })
    }
}

/// Single-sample active-region path. The activity genotyper supplies its
/// own configured calculator and PL-rounded genotype log likelihoods.
#[cfg(feature = "jvm-free")]
pub fn calculateSingleSampleRefVsAnyActiveStateProfileValue(
    alleleFrequencyCalculator: &AlleleFrequencyCalculator,
    log10GenotypeLikelihoods: Option<&[f64]>,
) -> HtsResult<f64> {
    let likelihoods = log10GenotypeLikelihoods.ok_or_else(|| {
        Failure(
            3,
            "java.lang.IllegalArgumentException: the input likelihoods cannot be null".into(),
        )
    })?;
    alleleFrequencyCalculator.calculateSingleSampleBiallelicNonRefPosterior(likelihoods, true)
}
