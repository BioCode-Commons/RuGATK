//! Read-backed HC annotations, in the order resolved by the command line.
//! Optional native overlap tracks are applied before HC reverse trimming.
//! Annotation expressions, fragment annotations and founder restriction
//! require separate support. Other INFO requests fail
//! explicitly instead of silently using the no-read genotyping logic.
#![allow(non_snake_case)]

use super::InfoFieldAnnotation;
use crate::{
    annotation_utils_native::{formatFourDecimals, formatThreeDecimals},
    coverage_native,
    depth_per_allele_by_sample_native::{self as ad, AlleleDepths},
    depth_per_sample_hc_native::DepthPerSampleHC,
    failure::{Failure, HtsResult},
    gatk_vcf_constants::INBREEDING_COEFFICIENT_KEY,
    gatk_vcf_constants::{
        EXCESS_HET_KEY, FISHER_STRAND_KEY, QUAL_BY_DEPTH_KEY, RAW_MAPPING_QUALITY_WITH_DEPTH_KEY,
        STRAND_ODDS_RATIO_KEY,
    },
    genotype_utils_native::{computeDiploidGenotypeCounts, sampleCount},
    genotyping_data::BorrowedReadLikelihoods,
    inbreeding_coeff::calculateIC,
    math_utils_native::Log10Math,
    qual_by_depth_native,
    rank_sum_test_native::{RankSumTest, RankedReads},
    rms_mapping_quality_native as mq,
    strand_bias_by_sample_native::StrandBiasBySample,
    strand_bias_test_native::{getContingencyTable, getTableFromSamples, StrandTables},
    utils::GaussianSource,
};
use ruhtsjdk::htsjdk::{
    samtools::SAMRecord,
    variant::{
        variantcontext::{
            Genotype, GenotypeBuilder, GenotypesContext, VariantAttribute, VariantContext,
            VariantContextBuilder,
        },
        vcf::VCFConstants,
    },
};

fn failure(e: impl std::fmt::Display) -> Failure {
    Failure(3, e.to_string())
}

#[derive(Debug, Clone, Copy, Eq, PartialEq)]
pub enum GenotypeAnnotation {
    DepthPerAlleleBySample,
    DepthPerSampleHC,
    StrandBiasBySample,
}

/// Rank sums for positions and base qualities additionally need the aligned record.
pub trait AnnotationRead {
    fn getMappingQuality(&self) -> i32;
    fn isReverseStrand(&self) -> bool;
    fn alignment(&self) -> HtsResult<&SAMRecord> {
        Err(Failure(
            69,
            "Rank sum requires aligned read evidence".to_string(),
        ))
    }
}
impl AnnotationRead for SAMRecord {
    fn getMappingQuality(&self) -> i32 {
        SAMRecord::getMappingQuality(self)
    }
    fn alignment(&self) -> HtsResult<&SAMRecord> {
        Ok(self)
    }
    fn isReverseStrand(&self) -> bool {
        self.getReadNegativeStrandFlag()
    }
}
impl<R: AnnotationRead> AnnotationRead for &R {
    fn getMappingQuality(&self) -> i32 {
        R::getMappingQuality(self)
    }
    fn alignment(&self) -> HtsResult<&SAMRecord> {
        R::alignment(self)
    }
    fn isReverseStrand(&self) -> bool {
        R::isReverseStrand(self)
    }
}

/// Sample and read order match the caller's post-filtering likelihood
/// matrix. Each row may have unused capacity beyond its evidence count.
pub struct ReadEvidence<'a, R> {
    pub likelihoods: BorrowedReadLikelihoods<'a>,
    pub sampleNames: &'a [&'a str],
    pub reads: &'a [&'a [R]],
    pub isNaturalLog: bool,
}

impl<R: AnnotationRead> ReadEvidence<'_, R> {
    fn validate(&self) -> HtsResult<()> {
        if self.sampleNames.len() != self.reads.len()
            || self.likelihoods.matrices.len() != self.reads.len()
            || self
                .reads
                .iter()
                .zip(self.likelihoods.matrices)
                .any(|(r, m)| r.len() != m.evidenceCount)
        {
            return Err(failure("Inconsistent sample and evidence counts"));
        }
        Ok(())
    }
    fn indexOfSample(&self, name: Option<&str>) -> HtsResult<usize> {
        self.sampleNames
            .iter()
            .position(|&s| Some(s) == name)
            .ok_or_else(|| failure("Missing sample in read likelihoods"))
    }
    fn sampleTable(&self, vc: &VariantContext, i: usize) -> HtsResult<[i32; 4]> {
        getContingencyTable(
            vc,
            self.likelihoods.alleles,
            self.likelihoods.matrices[i],
            self.isNaturalLog,
            |j| Ok(self.reads[i][j].isReverseStrand()),
        )
    }
    fn tables(&self, vc: &VariantContext) -> HtsResult<StrandTables> {
        if let Some(tables) = getTableFromSamples(vc.getGenotypes())? {
            return Ok(tables);
        }
        let mut tables = StrandTables::default();
        for i in 0..self.sampleNames.len() {
            tables.addSample(self.sampleTable(vc, i)?);
        }
        Ok(tables)
    }
}

#[derive(Default)]
pub struct VariantAnnotatorEngine {
    depth: DepthPerSampleHC,
    strands: StrandBiasBySample,
    warnedInbreedingCoeff: bool,
    overlaps: Option<crate::variant_overlap_annotator_native::VariantOverlapAnnotator>,
    asMappingQuality: crate::as_rms_mapping_quality_native::ReadLikelihoods,
}

impl VariantAnnotatorEngine {
    pub(crate) fn withOverlaps(
        mut self,
        overlaps: crate::variant_overlap_annotator_native::VariantOverlapAnnotator,
    ) -> Self {
        self.overlaps = Some(overlaps);
        self
    }

    pub(crate) fn overlapHeaderLines(
        &self,
        lines: &mut Vec<ruhtsjdk::htsjdk::variant::vcf::VCFMetadataLine>,
    ) -> HtsResult<()> {
        self.overlaps
            .as_ref()
            .map_or(Ok(()), |overlaps| overlaps.getOverlapNames(lines))
    }

    pub(crate) fn close(&mut self) -> HtsResult<()> {
        self.overlaps
            .as_mut()
            .map_or(Ok(()), |overlaps| overlaps.close())
    }

    fn annotateGenotypes<R: AnnotationRead>(
        &mut self,
        vc: &VariantContext,
        likelihoods: &ReadEvidence<'_, R>,
        annotations: &[GenotypeAnnotation],
        warn: &mut impl FnMut(&str),
    ) -> HtsResult<GenotypesContext> {
        let mut genotypes = GenotypesContext::withCapacity(vc.getNSamples()).map_err(failure)?;
        let site = AlleleDepths::new(
            vc,
            likelihoods.likelihoods.alleles,
            likelihoods.isNaturalLog,
        );
        for g in vc.getGenotypes().iterator().map_err(failure)? {
            let mut gb = GenotypeBuilder::fromGenotype(g);
            // Uncalled samples still see present likelihoods, but none of
            // these genotype annotations looks up a matrix for them.
            let matrix = if g.isCalled() {
                likelihoods.likelihoods.matrices[likelihoods.indexOfSample(g.getSampleName())?]
            } else {
                crate::genotyping_data::SampleMatrix {
                    values: &[],
                    evidenceCount: 0,
                }
            };
            let mut sample = site.sample(g, Some(matrix));
            for annotation in annotations {
                match annotation {
                    GenotypeAnnotation::DepthPerAlleleBySample => {
                        ad::annotate(&mut sample, &mut gb)?
                    }
                    GenotypeAnnotation::DepthPerSampleHC => {
                        self.depth.annotate(&sample, &mut gb, warn)?
                    }
                    GenotypeAnnotation::StrandBiasBySample => self.strands.annotate(
                        vc,
                        g,
                        &mut gb,
                        Some(|| {
                            likelihoods
                                .sampleTable(vc, likelihoods.indexOfSample(g.getSampleName())?)
                        }),
                        warn,
                    )?,
                }
            }
            genotypes.add(gb.make()).map_err(failure)?;
        }
        Ok(genotypes)
    }

    /// Each INFO implementation sees the same genotype-annotated VC. No
    /// earlier INFO annotation writes through into later annotations.
    #[allow(clippy::too_many_arguments)]
    pub fn annotateContext<R: AnnotationRead>(
        &mut self,
        vc: VariantContext,
        likelihoods: &ReadEvidence<'_, R>,
        genotypeAnnotations: &[GenotypeAnnotation],
        infoAnnotations: &[InfoFieldAnnotation],
        useRawAnnotations: bool,
        math: &Log10Math,
        random: &mut dyn GaussianSource,
        warn: &mut impl FnMut(&str),
    ) -> HtsResult<VariantContext> {
        use InfoFieldAnnotation as Info;
        likelihoods.validate()?;
        let vc = if genotypeAnnotations.is_empty() {
            vc
        } else {
            let genotypes = self.annotateGenotypes(&vc, likelihoods, genotypeAnnotations, warn)?;
            let mut builder = VariantContextBuilder::fromOwnedVariant(vc);
            builder.genotypes(genotypes);
            builder.makeOwned().map_err(failure)?
        };
        let mut info = Vec::new();
        let mut tables = None;
        let mut ranked = None;
        let mut fractional = None;
        let genotypes = vc.getGenotypes();
        for (i, &annotation) in infoAnnotations.iter().enumerate() {
            let result = match annotation {
                Info::InbreedingCoeff => {
                    if genotypes.size() < 10 || !vc.isVariant() {
                        if !self.warnedInbreedingCoeff {
                            warn(&format!(
                                "InbreedingCoeff will not be calculated at position {}:{} and possibly subsequent; at least 10 samples must have called genotypes",
                                vc.getContig(), vc.getStart()
                            ));
                            self.warnedInbreedingCoeff = true;
                        }
                        continue;
                    }
                    let t = match fractional.take() {
                        Some(counts) => counts,
                        None => computeDiploidGenotypeCounts(&vc, genotypes, false, math)?,
                    };
                    let n = sampleCount(genotypes, true)?;
                    let f = calculateIC(t.getRefs(), t.getHets(), t.getHoms(), n);
                    if n < 10 {
                        if !self.warnedInbreedingCoeff {
                            warn("InbreedingCoeff will not be calculated for at least one position; at least 10 samples must have called genotypes");
                            self.warnedInbreedingCoeff = true;
                        }
                        continue;
                    }
                    Some((INBREEDING_COEFFICIENT_KEY, formatFourDecimals(f)))
                }
                Info::BaseQualityRankSumTest
                | Info::MappingQualityRankSumTest
                | Info::ReadPosRankSumTest => {
                    let test = match annotation {
                        Info::BaseQualityRankSumTest => RankSumTest::BaseQuality,
                        Info::MappingQualityRankSumTest => RankSumTest::MappingQuality,
                        _ => RankSumTest::ReadPosition,
                    };
                    if ranked.is_none() {
                        ranked = Some(RankedReads::new(&vc, likelihoods)?);
                    }
                    ranked
                        .as_ref()
                        .expect("prepared rank sums")
                        .annotate(&vc, test)?
                }
                Info::Coverage => coverage_native::annotate(Some(&likelihoods.likelihoods))
                    .map(|s| (VCFConstants::DEPTH_KEY, s)),
                Info::ChromosomeCounts => {
                    info.extend(crate::chromosome_counts_native::annotate(&vc)?);
                    continue;
                }
                Info::ExcessHet => {
                    let genotypes = vc.getGenotypes();
                    if genotypes.isEmpty() || !vc.isVariant() {
                        continue;
                    }
                    let both = genotypes.size() >= 10
                        && infoAnnotations[i + 1..].contains(&InfoFieldAnnotation::InbreedingCoeff)
                        && genotypes
                            .iterator()
                            .is_ok_and(|mut g| g.all(|x| x.hasPL() || x.getGQ() >= -1));
                    let counts = if both {
                        let (rounded, raw) =
                            crate::genotype_utils_native::computeBothDiploidGenotypeCounts(
                                &vc, genotypes, math,
                            )?;
                        fractional = Some(raw);
                        rounded
                    } else {
                        computeDiploidGenotypeCounts(&vc, genotypes, true, math)?
                    };
                    let (n, score) = crate::excess_het_native::calculateEH(
                        counts,
                        sampleCount(genotypes, false)?,
                        math,
                    )?;
                    (n >= 1).then(|| (EXCESS_HET_KEY, formatFourDecimals(score)))
                }
                Info::FisherStrand | Info::StrandOddsRatio => {
                    if !vc.isVariant() {
                        continue;
                    }
                    let tables = match tables {
                        Some(v) => v,
                        None => {
                            let v = likelihoods.tables(&vc)?;
                            tables = Some(v);
                            v
                        }
                    };
                    if annotation == Info::FisherStrand {
                        let fs = crate::fisher_strand::native::phredForTable(tables.fisher, math)?;
                        Some((FISHER_STRAND_KEY, formatThreeDecimals(fs)))
                    } else {
                        let sor =
                            crate::strand_odds_ratio::native::calculateSOR(tables.odds, f64::ln);
                        Some((STRAND_ODDS_RATIO_KEY, formatThreeDecimals(sor)))
                    }
                }
                Info::QualByDepth => {
                    qual_by_depth_native::annotateWithEvidence(&vc, random, |sample| {
                        let idx = likelihoods.indexOfSample(sample)?;
                        Ok(Some(likelihoods.reads[idx].len() as i32))
                    })?
                    .map(|s| (QUAL_BY_DEPTH_KEY, s))
                }
                Info::RMSMappingQuality => {
                    let qualities = likelihoods
                        .reads
                        .iter()
                        .flat_map(|rs| rs.iter().map(AnnotationRead::getMappingQuality));
                    if useRawAnnotations {
                        mq::annotateRawData(qualities)
                            .map(|s| (RAW_MAPPING_QUALITY_WITH_DEPTH_KEY, s))
                    } else {
                        mq::annotate(qualities).map(|s| (VCFConstants::RMS_MAPPING_QUALITY_KEY, s))
                    }
                }
                Info::ASRMSMappingQuality => {
                    let value = self.asMappingQuality.annotate(
                        &vc,
                        likelihoods,
                        useRawAnnotations,
                        warn,
                    )?;
                    let key = if useRawAnnotations {
                        crate::gatk_vcf_constants::AS_RAW_RMS_MAPPING_QUALITY_KEY
                    } else {
                        crate::gatk_vcf_constants::AS_RMS_MAPPING_QUALITY_KEY
                    };
                    Some((key, value))
                }
                // In fixed GATK 4.7 RawGtCount.annotate and annotateRawData
                // both return null. Its header/reduction role is intentional;
                // do not synthesize counts from this read-backed call.
                Info::RawGtCount => None,
                other => {
                    return Err(Failure(
                        69,
                        format!("Unsupported HC read annotation {other:?}"),
                    ))
                }
            };
            if let Some((k, v)) = result {
                info.push((k.to_string(), VariantAttribute::String(v)));
            }
        }
        let annotated = if info.is_empty() {
            vc
        } else {
            let mut builder = VariantContextBuilder::fromOwnedVariant(vc);
            for (k, v) in info {
                builder.attribute(k, v);
            }
            builder.makeOwned().map_err(failure)?
        };
        // GATK annotates overlaps after INFO/genotypes and before HC reverse
        // trimming. Do not annotate finalized reference-confidence blocks.
        match self.overlaps.as_mut() {
            Some(overlaps) => overlaps.annotateOverlaps(annotated),
            None => Ok(annotated),
        }
    }
}

pub(crate) fn annotateGenotypesWith(
    vc: VariantContext,
    mut annotate: impl FnMut(&VariantContext, &Genotype, &mut GenotypeBuilder) -> HtsResult<()>,
) -> HtsResult<VariantContext> {
    use crate::variant_walker_base_native::internal;
    use std::sync::Arc;
    let mut genotypes = Vec::with_capacity(vc.getNSamples() as usize);
    for gt in vc.getGenotypes().iterator().map_err(internal)? {
        let mut gb = GenotypeBuilder::fromGenotype(gt);
        annotate(&vc, gt, &mut gb)?;
        genotypes.push(Arc::new(gb.make()));
    }
    let mut builder = VariantContextBuilder::fromOwnedVariant(vc);
    builder.genotypes(GenotypesContext::fromGenotypes(genotypes));
    builder.makeOwned().map_err(internal)
}

/// Apply the selected jumbo annotations to the trimmed allele matrix. Sample
/// indices follow the likelihood matrix and need not match genotype order.
pub fn annotateFragments(
    vc: VariantContext,
    samples: &[&str],
    fragments: &[crate::allele_likelihoods_native::MarginalizedEvidence<'_, '_>],
    fragmentDepth: bool,
    orientationBias: bool,
) -> HtsResult<VariantContext> {
    use crate::{
        gatk_annotation_registry::annotation::{
            fragment_depth_per_allele_by_sample as depth,
            orientation_bias_read_counts as orientation,
        },
        genotyping_data::SampleMatrix,
    };
    if !fragmentDepth && !orientationBias {
        return Ok(vc);
    }
    if samples.len() != fragments.len()
        || fragments
            .iter()
            .any(|f| f.rows().len() != vc.getAlleles().len())
    {
        return Err(failure(
            "Fragment likelihoods do not match the genotyped alleles and samples",
        ));
    }
    annotateGenotypesWith(vc, |vc, gt, gb| {
        let index = samples
            .iter()
            .position(|s| Some(*s) == gt.getSampleName())
            .ok_or_else(|| failure("Missing fragment sample"))?;
        let f = &fragments[index];
        if fragmentDepth {
            let site = AlleleDepths::new(vc, vc.getAlleles(), f.isNaturalLog);
            let lh = SampleMatrix {
                values: f.rows(),
                evidenceCount: f.evidence().len(),
            };
            depth::annotate(&site.sample(gt, Some(lh)), gb)?;
        }
        if orientationBias {
            orientation::annotate(vc, f, gb)?;
        }
        Ok(())
    })
}

#[path = "somatic.rs"]
mod somatic;
