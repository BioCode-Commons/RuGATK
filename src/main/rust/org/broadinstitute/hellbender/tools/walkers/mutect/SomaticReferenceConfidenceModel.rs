//! Somatic reference-versus-alternate evaluation on a single sample's pileup.
#![allow(non_snake_case)]
use crate::{
    beta_distribution_shape::BetaDistributionShape,
    failure::HtsResult,
    gatk_vcf_constants::TUMOR_LOG_10_ODDS_KEY,
    mutect2_engine_native::PileupMath,
    pileup_element::{CigarIndexError, PileupReadBases, PileupReadQualities},
    queryname_sam::exception,
    read_pileup::ReadPileup,
    somatic_clustering_model::ln,
    somatic_ref_vs_any_result::SomaticRefVsAnyResult,
    variant_walker_base_native::internal,
};
use ruhtsjdk::htsjdk::variant::variantcontext::{Allele, GenotypeBuilder, VariantAttribute};
pub struct SomaticReferenceConfidenceModel {
    afPrior: Option<BetaDistributionShape>,
    math: PileupMath,
}
fn bounds(e: CigarIndexError) -> crate::failure::Failure {
    exception("java.lang.ArrayIndexOutOfBoundsException", e.to_string())
}

impl SomaticReferenceConfidenceModel {
    /// Only sample cardinality and these two arguments affect the somatic
    /// model. Flow and germline deletion settings do not enter this override.
    pub fn new(
        sampleCount: usize,
        indelInformativeDepthIndelSize: i32,
        minAF: f64,
    ) -> HtsResult<Self> {
        if sampleCount == 0 {
            return Err(exception(
                "java.lang.IllegalArgumentException",
                "samples cannot be empty",
            ));
        }
        if indelInformativeDepthIndelSize < 0 {
            return Err(exception("java.lang.IllegalArgumentException",
            format!("indelInformativeDepthIndelSize must be >= 1 but got {indelInformativeDepthIndelSize}")));
        }
        if !(0.0..1.0).contains(&minAF) {
            return Err(exception(
                "java.lang.IllegalArgumentException",
                "minAF must be < 1 and >= 0",
            ));
        }
        let afPrior = if minAF == 0. {
            None
        } else {
            Some(BetaDistributionShape::new(1. - ln(2.) / ln(minAF), 1.)?)
        };
        Ok(Self {
            afPrior,
            math: PileupMath::default(),
        })
    }
    pub fn calcGenotypeLikelihoodsOfRefVsAny<R: PileupReadBases + PileupReadQualities + ?Sized>(
        &mut self,
        _ploidy: i32,
        pileup: &ReadPileup<R>,
        refBase: u8,
        minBaseQual: i8,
        readsWereRealigned: bool,
    ) -> HtsResult<SomaticRefVsAnyResult> {
        let mut result = SomaticRefVsAnyResult::new();
        let mut altQuals = Vec::with_capacity(pileup.elements().len() / 20);
        for element in pileup.elements() {
            let quality = element.getQual().map_err(bounds)?;
            if !element.isDeletion() && quality <= minBaseQual {
                continue;
            }
            let mismatch = element.getBase().map_err(bounds)? != refBase || element.isDeletion();
            let isAlt = mismatch
                || (!readsWereRealigned
                    && (element.isBeforeDeletionStart().map_err(bounds)?
                        || element.isAfterDeletionEnd().map_err(bounds)?
                        || element.isBeforeInsertion().map_err(bounds)?
                        || element.isAfterInsertion().map_err(bounds)?
                        || element.isNextToSoftClip().map_err(bounds)?));
            if isAlt {
                altQuals.push(quality);
                result.counts.nonRefDepth = result.counts.nonRefDepth.wrapping_add(1);
            } else {
                result.counts.refDepth = result.counts.refDepth.wrapping_add(1);
            }
        }
        let lod = self.math.logLikelihoodRatio(
            result.counts.refDepth,
            &altQuals,
            1,
            self.afPrior.as_ref(),
        )?;
        result.lods.set(&Allele::NON_REF_ALLELE, lod)?;
        Ok(result)
    }
    pub fn addGenotypeData(
        &self,
        result: &SomaticRefVsAnyResult,
        gb: &mut GenotypeBuilder,
    ) -> HtsResult<()> {
        let tlod = result.lods.get(&Allele::NON_REF_ALLELE)? * std::f64::consts::LOG10_E;
        gb.attribute(TUMOR_LOG_10_ODDS_KEY, VariantAttribute::Double(tlod))
            .map_err(internal)?;
        Ok(())
    }
    /// The somatic model deliberately performs no germline indel comparison.
    pub fn doIndelRefConfCalc<R: PileupReadBases + ?Sized>(
        &self,
        _ploidy: i32,
        _reference: &[u8],
        _pileup: &ReadPileup<R>,
        _refOffset: i32,
        _homRefCalc: &mut SomaticRefVsAnyResult,
    ) {
    }
}
