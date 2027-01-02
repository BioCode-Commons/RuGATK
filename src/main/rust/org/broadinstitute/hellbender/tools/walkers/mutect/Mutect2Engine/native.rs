//! Resource attributes, pileup likelihoods and active-region base qualities.
#![allow(non_snake_case)]
use crate::{failure::HtsResult, queryname_sam::exception};
use ruhtsjdk::htsjdk::variant::variantcontext::{VariantAttribute as Value, VariantContext};
use rupicard_jdk::java::lang::{double::parseDouble, j_str::JStr};

pub(crate) fn getAttributeAsDoubleList(
    vc: &VariantContext,
    key: &str,
    defaultValue: f64,
) -> HtsResult<Vec<f64>> {
    vc.getCommonInfo().getAttributeAsList(key).into_iter().map(|v| match v {
        Value::Null | Value::Missing => Ok(defaultValue),
        Value::Integer(x) => Ok(f64::from(x)),
        Value::Long(x) => Ok(x as f64),
        Value::Float(x) => Ok(f64::from(x)),
        Value::Double(x) => Ok(x),
        Value::String(s) if s == "." => Ok(defaultValue),
        Value::String(s) => parseDouble(&JStr::from(s.as_str())).map_err(|_| {
            let s = s.trim_matches(|c| c <= ' ');
            exception("java.lang.NumberFormatException", if s.is_empty() {
                "empty String".to_owned()
            } else {
                format!("For input string: \"{s}\"")
            })
        }),
        _ => Err(exception("java.lang.ClassCastException", "Cannot cast resource value to String")),
    }).collect()
}

/// Numeric state for somatic reference confidence. Integer digammas are
/// shared only within one traversal, matching the release's cache bounds.
#[derive(Default)]
pub struct PileupMath {
    digammas:Vec<f64>
}

/// Mutect2Engine.logLikelihoodRatio(int, int, double). The same quality
/// applies to every copy of the alternate allele in this pruning pass.
pub struct ConstantErrorModel<'a> {
    math: &'a mut PileupMath,
    errorProbability: f64,
    quality: Option<i8>,
    byCount: std::collections::HashMap<(i32, i32), f64>,
}

impl<'a> ConstantErrorModel<'a> {
    pub fn new(math: &'a mut PileupMath, errorProbability: f64) -> Self {
        Self { math, errorProbability, quality: None, byCount: Default::default() }
    }

    pub fn logLikelihoodRatio(&mut self, nRef: i32, nAlt: i32) -> HtsResult<f64> {
        if let Some(&result) = self.byCount.get(&(nRef, nAlt)) {
            return Ok(result);
        }
        // A chain from source to sink has zero log odds on both sides.
        // Such a graph never asks QualityUtils to validate an error rate.
        let quality = match self.quality {
            Some(q) => q,
            None => {
                let q = crate::quality_utils::errorProbToQual(self.errorProbability)?;
                self.quality = Some(q);
                q
            }
        };
        let result = self.math.logLikelihoodRatio(nRef, &[quality], nAlt, None)?;
        self.byCount.insert((nRef, nAlt), result);
        Ok(result)
    }
}

impl PileupMath {
    fn digamma(&mut self,i:i32)->HtsResult<f64>{
        if i<0 {return Err(exception("java.lang.IllegalArgumentException",format!("Cache doesn't apply to negative number {i}")));}
        if i>=100_000 {return Ok(commons_math::special::digamma(f64::from(i)));}
        let i=i as usize;
        if i>=self.digammas.len(){
            let start=self.digammas.len();
            let end=(start*2).max(i+10);
            self.digammas.extend((start..end).map(|k|if k==0{f64::NEG_INFINITY}else{commons_math::special::digamma(k as f64)}));
        }
        Ok(self.digammas[i])
    }
    pub fn logLikelihoodRatio(&mut self,nRef:i32,altQuals:&[i8],repeatFactor:i32,
        afPrior:Option<&crate::beta_distribution_shape::BetaDistributionShape>)->HtsResult<f64>{
        use crate::{math_utils::fastBernoulliEntropy,natural_log_utils_native::log1mexp,somatic_clustering_model::ln,variant_walker_base_native::internal};
        use commons_math::{combinatorics::binomial_coefficient_log,special::{fast_exp_35,log_gamma}};
        use rupicard_core::picard::fingerprint::haplotype_probabilities_using_log_likelihoods::probability_pow10;
        use rupicard_jdk::java::lang::math::exp_f64;
        use std::sync::OnceLock;

        // Java's byte-quality caches cover 0..=254. Keep the sentinel 255
        // outside the table so a missing quality still raises the same error.
        static QUALITIES:OnceLock<[(f64,f64,f64);255]>=OnceLock::new();
        let cache=QUALITIES.get_or_init(||std::array::from_fn(|i|{
            let q=i as f64;
            let logEpsilon=q*(-std::f64::consts::LN_10/10.);
            (probability_pow10(q / -10.),logEpsilon,log1mexp(logEpsilon,exp_f64))
        }));
        let nAlt=(altQuals.len()as i32).wrapping_mul(repeatFactor);
        let n=nRef.wrapping_add(nAlt);
        let fTildeRatio=fast_exp_35(self.digamma(nRef.wrapping_add(1))?-self.digamma(nAlt.wrapping_add(1))?);
        let mut readSum=0.;
        for &q in altQuals {
            let &(epsilon,logEpsilon,logOneMinusEpsilon)=cache.get(q as u8 as usize)
                .ok_or_else(||exception("java.lang.ArrayIndexOutOfBoundsException","Index 255 out of bounds for length 255"))?;
            let zBarAlt=(1.-epsilon)/(1.-epsilon+epsilon*fTildeRatio);
            readSum+=zBarAlt*(logOneMinusEpsilon-logEpsilon)+fastBernoulliEntropy(zBarAlt);
        }
        let betaEntropy=if let Some(prior)=afPrior {
            let alpha=prior.getAlpha();
            let beta=prior.getBeta();
            log_gamma(alpha+beta)-log_gamma(alpha)-log_gamma(beta)
                -log_gamma(alpha+beta+f64::from(n))+log_gamma(alpha+f64::from(nAlt))+log_gamma(beta+f64::from(nRef))
        }else{
            -ln(f64::from(n.wrapping_add(1))) - binomial_coefficient_log(n,nAlt).map_err(internal)?
        };
        Ok(betaEntropy+readSum*f64::from(repeatFactor))
    }
}

use crate::{
    base_utils::{baseIndexToSimpleBase, simpleBaseToBaseIndex},
    pileup_element::{
        CigarIndexError, PileupElement, PileupRead, PileupReadBases, PileupReadQualities,
    },
    read_pileup::ReadPileup,
};

pub const INDEL_START_QUAL: i32 = 30;
pub const INDEL_CONTINUATION_QUAL: i32 = 10;
pub const MINIMUM_BASE_QUALITY: i8 = 6;

/// The extra GATKRead fields used only for substitutions. Implementations
/// should expose mate state from the read, without looking up its mate.
pub trait ActivityRead: PileupReadBases + PileupReadQualities {
    fn isProperlyPaired(&self) -> bool;
    fn mateIsUnmapped(&self) -> bool;
    fn getMateStart(&self) -> i32;
    fn getLength(&self) -> i32;
}

fn getCurrentOrFollowingIndelLength<R: PileupRead + ?Sized>(
    pe: &PileupElement<R>,
) -> Result<i32, CigarIndexError> {
    if pe.isDeletion() {
        Ok(pe.getCurrentCigarElement().length)
    } else {
        pe.getLengthOfImmediatelyFollowingIndel()
    }
}

fn indelQual(length: i32) -> i8 {
    INDEL_START_QUAL
        .wrapping_add(length.wrapping_sub(1).wrapping_mul(INDEL_CONTINUATION_QUAL))
        .min(i8::MAX as i32) as i8
}

fn isNextToUsefulSoftClip<R: PileupReadQualities + ?Sized>(
    pe: &PileupElement<R>,
    qual: i8,
) -> Result<bool, CigarIndexError> {
    let offset = pe.getOffset();
    Ok(qual > MINIMUM_BASE_QUALITY
        && ((pe.isBeforeSoftClip()?
            && pe.getRead().getBaseQuality(offset.wrapping_add(1))? > MINIMUM_BASE_QUALITY)
            || (pe.isAfterSoftClip()?
                && pe.getRead().getBaseQuality(offset.wrapping_sub(1))? > MINIMUM_BASE_QUALITY)))
}

/// Six ordered quality vectors in A,C,G,T,other,indel order. Both sample
/// buffers of one engine use the same correction from M2ArgumentCollection.
pub struct PileupQualBuffer {
    multipleSubstitutionBaseQualCorrection: f64,
    buffers: [Vec<i8>; 6],
    sums: [i64; 6],
}
impl PileupQualBuffer {
    const OTHER_SUBSTITUTION: usize = 4;
    const INDEL: usize = 5;

    pub fn new(multipleSubstitutionQualCorrection: f64) -> Self {
        Self {
            multipleSubstitutionBaseQualCorrection: multipleSubstitutionQualCorrection,
            buffers: Default::default(),
            sums: [0; 6],
        }
    }

    pub fn accumulateQuals<R: ActivityRead + ?Sized>(
        &mut self,
        pileup: &ReadPileup<R>,
        position: i32,
        refBase: u8,
        pcrErrorQual: i32,
    ) -> Result<(), CigarIndexError> {
        self.clear();
        for pe in pileup.elements() {
            let indelLength = getCurrentOrFollowingIndelLength(pe)?;
            if indelLength > 0 {
                self.accumulateIndel(indelQual(indelLength));
                continue;
            }
            let qual = pe.getQual()?;
            if isNextToUsefulSoftClip(pe, qual)? {
                self.accumulateIndel(indelQual(1));
            } else {
                // Preserve getBase even on a low-quality read.
                let base = pe.getBase()?;
                if base != refBase && qual > MINIMUM_BASE_QUALITY {
                    let read = pe.getRead();
                    let mateStart = if !read.isProperlyPaired() || read.mateIsUnmapped() {
                        i32::MAX
                    } else {
                        read.getMateStart()
                    };
                    let overlapsMate = mateStart <= position
                        && position < mateStart.wrapping_add(read.getLength());
                    let corrected = if overlapsMate {
                        i32::from(qual).min(pcrErrorQual / 2) as i8
                    } else {
                        qual
                    };
                    self.accumulateSubstitution(base, corrected);
                }
            }
        }
        Ok(())
    }

    pub fn likeliestIndexAndQuals(&self) -> (usize, &[i8]) {
        let (mut bestIndex, mut bestSum) = (0, 0);
        for (index, &sum) in self.sums.iter().enumerate() {
            if sum > bestSum {
                bestSum = sum;
                bestIndex = index;
            }
        }
        (bestIndex, &self.buffers[bestIndex])
    }
    pub fn likeliestIndexIsIndel(index: usize) -> bool {
        index == Self::INDEL
    }
    pub fn likeliestIndexIsSubstitution(index: usize) -> bool {
        index < Self::OTHER_SUBSTITUTION
    }
    pub fn getSubstitutionBase(index: usize) -> u8 {
        baseIndexToSimpleBase(index as i32)
    }
    fn accumulateSubstitution(&mut self, base: u8, qual: i8) {
        let index = simpleBaseToBaseIndex(base);
        if index == -1 {
            self.push(Self::OTHER_SUBSTITUTION, qual);
        } else {
            // JVM narrowing conversion goes through int before byte. A direct
            // f64 -> i8 cast would saturate above 127 instead of wrapping.
            let adjusted = f64::from(qual) + self.multipleSubstitutionBaseQualCorrection;
            self.push(index as usize, (adjusted as i32).min(254) as i8);
        }
    }
    fn accumulateIndel(&mut self, qual: i8) {
        self.push(Self::INDEL, qual);
    }
    fn push(&mut self, index: usize, qual: i8) {
        self.buffers[index].push(qual);
        self.sums[index] += i64::from(qual);
    }
    fn clear(&mut self) {
        self.buffers.iter_mut().for_each(Vec::clear);
        self.sums.fill(0);
    }
    pub fn qualSum(&self, index: usize) -> i64 {
        self.sums[index]
    }
}

use crate::{
    activity_profile_state::ActivityProfileState, m2_argument_collection::M2ArgumentCollection,
    simple_interval::SimpleInterval,
};
pub const MAX_ALT_FRACTION_IN_NORMAL: f64 = 0.3;
pub const MAX_NORMAL_QUAL_SUM: i64 = 100;

/// Supply a single locus from the traversal. Calls on the feature and
/// reference readers stay lazy, particularly on force-called and empty loci.
/// The two optional side effects are no-ops when their options are disabled.
pub trait ActivityContext<R: ActivityRead + ?Sized> {
    fn forceCall(&mut self) -> HtsResult<bool>;
    fn getBase(&mut self) -> HtsResult<u8>;
    fn addMismatchPercentageToReads(&mut self, pileup: &ReadPileup<R>) -> HtsResult<()>;
    fn isNormalSample(&self, read: &R) -> HtsResult<bool>;
    fn processF1R2(&mut self, tumorPileup: &ReadPileup<R>) -> HtsResult<()>;
    fn germlineResource(&mut self) -> HtsResult<&[VariantContext]>;
    fn inPanelOfNormals(&mut self) -> HtsResult<bool>;
}

/// Pileups are normally grouped by sample. Borrow a single run directly.
/// Multiple tumors or normals can be interleaved, so fall back to copying
/// in encounter order once a second run is observed.
fn sampleElements<'a, R: ActivityRead + ?Sized>(
    elements: &'a [PileupElement<'a, R>],
    ctx: &impl ActivityContext<R>,
    normal: bool,
) -> HtsResult<std::borrow::Cow<'a, [PileupElement<'a, R>]>> {
    use std::borrow::Cow;
    let mut range = 0..0;
    let mut selected = Vec::new();
    for (index, pe) in elements.iter().enumerate() {
        if ctx.isNormalSample(pe.getRead())? != normal {
            continue;
        }
        if range.is_empty() {
            range.start = index;
            range.end = index + 1;
        } else if index == range.end {
            range.end += 1;
        } else {
            if selected.is_empty() {
                selected.extend_from_slice(&elements[range.clone()]);
            }
            selected.push(*pe);
        }
    }
    Ok(if selected.is_empty() {
        Cow::Borrowed(&elements[range])
    } else {
        Cow::Owned(selected)
    })
}

/// Active-region evaluation before local assembly. The owning engine provides
/// the same per-sample pileups, resources, and statistics as Mutect2Engine.
pub struct ActivityEvaluator<'a> {
    mtac: &'a M2ArgumentCollection,
    tumorPileupQualBuffer: PileupQualBuffer,
    normalPileupQualBuffer: PileupQualBuffer,
    callableSites: i64,
    math: PileupMath,
}

impl<'a> ActivityEvaluator<'a> {
    pub fn new(mtac: &'a M2ArgumentCollection) -> Self {
        let correction = f64::from(mtac.activeRegionMultipleSubstitutionBaseQualCorrection);
        Self {
            mtac,
            tumorPileupQualBuffer: PileupQualBuffer::new(correction),
            normalPileupQualBuffer: PileupQualBuffer::new(correction),
            callableSites: 0,
            math: Default::default(),
        }
    }
    pub fn callableSites(&self) -> i64 {
        self.callableSites
    }

    pub fn isActive<R: ActivityRead + ?Sized>(
        &mut self,
        interval: SimpleInterval,
        pileup: Option<&ReadPileup<R>>,
        ctx: &mut impl ActivityContext<R>,
    ) -> HtsResult<ActivityProfileState> {
        if ctx.forceCall()? {
            return ActivityProfileState::new(interval, 1.);
        }
        let refBase = ctx.getBase()?;
        let Some(pileup) = pileup.filter(|p| !p.elements().is_empty()) else {
            return ActivityProfileState::new(interval, 0.);
        };
        ctx.addMismatchPercentageToReads(pileup)?;
        let depth = pileup.elements().len() as i32;
        if depth >= self.mtac.callableDepth {
            self.callableSites = self.callableSites.wrapping_add(1);
        }
        let hasNormal = self.mtac.hasNormal();
        let tumorElements;
        let tumor = if hasNormal {
            tumorElements = sampleElements(pileup.elements(), ctx, false)?;
            ReadPileup::new(&tumorElements)
        } else {
            // With no normal sample declared every read belongs to the tumor.
            // Still visit sample tags in order to preserve malformed RG errors.
            for pe in pileup.elements() {
                ctx.isNormalSample(pe.getRead())?;
            }
            ReadPileup::new(pileup.elements())
        };
        self.evaluateEvidence(interval, refBase, depth, tumor, ctx, |ctx| {
            sampleElements(pileup.elements(), ctx, true)
        })
    }

    fn evaluateEvidence<'r, R: ActivityRead + ?Sized + 'r, C: ActivityContext<R>>(
        &mut self,
        interval: SimpleInterval,
        refBase: u8,
        depth: i32,
        tumor: ReadPileup<'_, R>,
        ctx: &mut C,
        normal: impl FnOnce(&C) -> HtsResult<std::borrow::Cow<'r, [PileupElement<'r, R>]>>,
    ) -> HtsResult<ActivityProfileState> {
        let position = interval.getStart();
        ctx.processF1R2(&tumor)?;
        let bounds = |e: CigarIndexError| {
            exception("java.lang.ArrayIndexOutOfBoundsException", e.to_string())
        };
        self.tumorPileupQualBuffer
            .accumulateQuals(&tumor, position, refBase, self.mtac.pcrSnvQual)
            .map_err(bounds)?;
        let (bestTumor, quals) = self.tumorPileupQualBuffer.likeliestIndexAndQuals();
        let nRef = (tumor.elements().len() - quals.len()) as i32;
        let tumorLogOdds = self.math.logLikelihoodRatio(nRef, quals, 1, None)?;
        if tumorLogOdds < self.mtac.getInitialLogOdds() {
            return ActivityProfileState::new(interval, 0.);
        }
        if self.mtac.permutectTrainingDataset.is_some() {
            return ActivityProfileState::new(interval, 1.);
        }

        if !self.mtac.genotypeGermlineSites {
            if self.mtac.hasNormal() {
                let normalElements = normal(ctx)?;
                let normal = ReadPileup::new(&normalElements);
                self.normalPileupQualBuffer
                    .accumulateQuals(&normal, position, refBase, self.mtac.pcrSnvQual)
                    .map_err(bounds)?;
                let (bestNormal, normalQuals) =
                    self.normalPileupQualBuffer.likeliestIndexAndQuals();
                if bestNormal == bestTumor
                    && normalQuals.len() as f64
                        > normalElements.len() as f64 * MAX_ALT_FRACTION_IN_NORMAL
                    && self.normalPileupQualBuffer.qualSum(bestNormal) > MAX_NORMAL_QUAL_SUM
                {
                    return ActivityProfileState::new(interval, 0.);
                }
            } else {
                for vc in ctx.germlineResource()? {
                    let af = getAttributeAsDoubleList(vc, "AF", 0.)?;
                    let reference = vc.getReference();
                    for (i, freq) in af.into_iter().enumerate() {
                        if freq < self.mtac.maxPopulationAlleleFrequency {
                            continue;
                        }
                        let alt = vc
                            .getAlternateAllele(i as i32)
                            .map_err(|e| exception("java.lang.IndexOutOfBoundsException", e))?;
                        // The pinned release compares the first REF base, even
                        // though its comment refers to the alternate allele.
                        let indel = alt.length() != reference.length();
                        if (PileupQualBuffer::likeliestIndexIsIndel(bestTumor) && indel)
                            || (PileupQualBuffer::likeliestIndexIsSubstitution(bestTumor)
                                && !indel
                                && PileupQualBuffer::getSubstitutionBase(bestTumor)
                                    == *reference.getBases().first().ok_or_else(|| {
                                        exception(
                                            "java.lang.ArrayIndexOutOfBoundsException",
                                            "Index 0 out of bounds for length 0",
                                        )
                                    })?)
                        {
                            return ActivityProfileState::new(interval, 0.);
                        }
                    }
                }
            }
        }
        if !self.mtac.genotypePonSites && ctx.inPanelOfNormals()? {
            return ActivityProfileState::new(interval, 0.);
        }
        if depth < self.mtac.callableDepth {
            self.callableSites = self.callableSites.wrapping_add(1);
        }
        ActivityProfileState::new(interval, 1.)
    }
}

use crate::palindrome_artifact_clip_read_transformer::PalindromeArtifactClipReadTransformer;
use crate::reference_context_native::ReferenceContext;

pub const MIN_PALINDROME_SIZE: i32 = 5;
pub use crate::mutect2_engine::makeStandardMutect2ReadFilters;
pub(crate) fn readFilterDefaults() -> (i32, i32) {
    use crate::mutect2_engine::{READ_QUALITY_FILTER_THRESHOLD, MIN_READ_LENGTH};
    (READ_QUALITY_FILTER_THRESHOLD, MIN_READ_LENGTH)
}
pub fn makeStandardMutect2PostFilterReadTransformer(
    referencePath: impl AsRef<std::path::Path>,
    clipITRArtifacts: bool,
) -> HtsResult<Option<PalindromeArtifactClipReadTransformer>> {
    if !clipITRArtifacts {
        return Ok(None);
    }
    PalindromeArtifactClipReadTransformer::new(
        ReferenceContext::new(referencePath)?,
        MIN_PALINDROME_SIZE,
    )
    .map(Some)
}
pub fn getStandardMutect2AnnotationGroups() -> &'static [&'static str] {
    &["StandardMutectAnnotation"]
}

#[path = "traversal.rs"]
mod traversal;
pub use traversal::{SomaticFeatures, CALLABLE_SITES_NAME};
