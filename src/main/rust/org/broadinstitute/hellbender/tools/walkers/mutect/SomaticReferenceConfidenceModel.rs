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

// Match Mutect2Engine's three regions. The two flanks retain finalized
// reads, whereas only evidence retained by the HMM enters the center.
use crate::{
    assembly_based_caller_utils_native::{getPileupsOverReference, ReferenceEvidence},
    clipping_op_native::elements,
    gatk_variant_context_utils_native::getOverlappingVariantContext,
    queryname_sam::sam_error,
    reference_confidence_model::native::ReferenceRead,
    reference_context_native::ReferenceContext,
    simple_interval::SimpleInterval,
};
use ruhtsjdk::htsjdk::{
    samtools::{SAMFileHeader, SAMRecord},
    variant::variantcontext::{VariantContext, VariantContextBuilder},
};
use std::borrow::Borrow;

impl SomaticReferenceConfidenceModel {
    pub(crate) fn calculateRefConfidence<R: Borrow<SAMRecord>>(
        &mut self,
        sample: &str,
        header: &SAMFileHeader,
        span: &SimpleInterval,
        reference: &mut ReferenceContext,
        reads: &[R],
        calls: &[VariantContext],
    ) -> HtsResult<Vec<VariantContext>> {
        let contig = span.getContig();
        let bases = reference.getBases(contig, span.getStart(), span.getEnd())?;
        let cigars = reads
            .iter()
            .map(|r| r.borrow().getCigar().map(elements).map_err(sam_error))
            .collect::<HtsResult<Vec<_>>>()?;
        let evidence = reads
            .iter()
            .zip(&cigars)
            .map(|(r, cigar)| {
                let r = r.borrow();
                ReferenceEvidence::new(
                    r,
                    ReferenceRead::new(
                        r.getReadBases().unwrap_or_default(),
                        r.getBaseQualities().unwrap_or_default(),
                        cigar,
                    ),
                )
            })
            .collect::<HtsResult<Vec<_>>>()?;
        let pileups = getPileupsOverReference(header, span, &evidence)?;
        if bases.len() != pileups.len() {
            return Err(internal(
                "Inconsistent somatic reference and pileup lengths",
            ));
        }
        let mut result = Vec::with_capacity(bases.len());
        for (offset, (&base, pile)) in bases.iter().zip(&pileups).enumerate() {
            let pos = span.getStart() + offset as i32;
            if let Some(call) =
                getOverlappingVariantContext(contig, pos, calls).filter(|c| c.getStart() == pos)
            {
                result.push(call.clone());
                continue;
            }
            let pileup = ReadPileup::new(pile);
            let site = self.calcGenotypeLikelihoodsOfRefVsAny(
                2,
                &pileup,
                base,
                crate::reference_confidence_model::BASE_QUAL_THRESHOLD,
                true,
            )?;
            let allele = Allele::createByte(base, true).map_err(internal)?;
            let mut gb = GenotypeBuilder::withAlleles(sample, vec![allele.clone(); 2]);
            gb.AD(site.counts.getAD());
            gb.DP(site.counts.getDP());
            self.addGenotypeData(&site, &mut gb)?;
            let mut v = VariantContextBuilder::withLocation(
                "HC",
                contig,
                i64::from(pos),
                i64::from(pos),
                [allele, Allele::NON_REF_ALLELE],
            );
            v.genotypeList([gb.into_genotype()]);
            result.push(v.makeOwned().map_err(internal)?);
        }
        Ok(result)
    }
}
