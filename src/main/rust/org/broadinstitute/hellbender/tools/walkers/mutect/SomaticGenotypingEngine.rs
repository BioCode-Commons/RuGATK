//! Likelihood calculations on the tumor and normal allele matrices. The caller
//! provides the original row and column identities, in traversal order.
#![allow(non_snake_case)]
use crate::{
    copy_number_argument_validation_utils::illegalArgument,
    failure::HtsResult,
    likelihood_matrix::LikelihoodMatrix,
    natural_log_utils_native::{logSumExpWith, normalizeFromLogToLinearSpace},
    per_allele_collection::{PerAlleleCollection, Type},
    queryname_sam::exception,
    somatic_clustering_model::ln,
    somatic_likelihoods_engine::logEvidence,
    subsetted_likelihood_matrix::SubsettedLikelihoodMatrix,
};
use ruhtsjdk::htsjdk::variant::variantcontext::Allele;

pub struct SomaticGenotypingEngine {
    refPseudocount: f64,
    altPseudocount: f64,
}

impl SomaticGenotypingEngine {
    pub fn new(minAF: f64) -> Self {
        Self {
            refPseudocount: 1.,
            altPseudocount: if minAF == 0. {
                1.
            } else {
                1. - ln(2.) / ln(minAF)
            },
        }
    }

    pub fn makePriorPseudocounts(&self, numAlleles: usize) -> Vec<f64> {
        let mut prior = vec![self.altPseudocount; numAlleles];
        if let Some(x) = prior.first_mut() {
            *x = self.refPseudocount;
        }
        prior
    }

    pub fn somaticLogOdds<E>(
        &self,
        logMatrix: LikelihoodMatrix<'_>,
        alleles: &[Allele],
        evidence: &[E],
    ) -> HtsResult<PerAlleleCollection<f64>> {
        if alleles.contains(&Allele::NON_REF_ALLELE)
            && alleles.last() != Some(&Allele::NON_REF_ALLELE)
        {
            return Err(exception(
                "java.lang.IllegalStateException",
                "<NON_REF> must be last in the allele list.",
            ));
        }
        if alleles.len() != logMatrix.rows().len()
            || evidence.len() != logMatrix.evidenceCount() as usize
        {
            return Err(illegalArgument(
                "Allele and evidence counts must match the source matrix",
            ));
        }
        let logEvidenceWithAllAlleles = if logMatrix.evidenceCount() == 0 {
            0.
        } else {
            logEvidence(logMatrix, &self.makePriorPseudocounts(alleles.len()))?
        };
        let mut lods = PerAlleleCollection::new(Type::ALT_ONLY);
        let refIndex = Self::getRefIndex(alleles)?;
        for (a, allele) in alleles.iter().enumerate() {
            if a == refIndex {
                continue;
            }
            let without =
                SubsettedLikelihoodMatrix::excludingAllele(logMatrix, alleles, evidence, allele)?;
            let logEvidenceWithoutThisAllele = if without.evidenceCount() == 0 {
                0.
            } else {
                let rows = without.borrowedRows();
                let projected = LikelihoodMatrix::new(&rows, without.evidenceCount())
                    .map_err(illegalArgument)?;
                logEvidence(projected, &self.makePriorPseudocounts(rows.len()))?
            };
            lods.setAlt(
                allele,
                logEvidenceWithAllAlleles - logEvidenceWithoutThisAllele,
            )?;
        }
        Ok(lods)
    }

    pub fn getEffectiveCounts(logLikelihoodMatrix: LikelihoodMatrix<'_>) -> HtsResult<Vec<f64>> {
        let rows = logLikelihoodMatrix.rows();
        let mut counts = vec![0.; rows.len()];
        if logLikelihoodMatrix.evidenceCount() == 0 {
            return Ok(counts);
        }
        let mut column = vec![0.; rows.len()];
        for read in 0..logLikelihoodMatrix.evidenceCount() as usize {
            for (value, row) in column.iter_mut().zip(rows) {
                *value = row[read];
            }
            normalizeFromLogToLinearSpace(&mut column, ln)?;
            if read == 0 {
                counts.copy_from_slice(&column);
            } else {
                for (count, &value) in counts.iter_mut().zip(&column) {
                    *count += value;
                }
            }
        }
        Ok(counts)
    }

    pub fn diploidAltLogOdds(
        matrix: LikelihoodMatrix<'_>,
        alleles: &[Allele],
    ) -> HtsResult<PerAlleleCollection<f64>> {
        let refIndex = Self::getRefIndex(alleles)?;
        let rows = matrix.rows();
        if alleles.len() != rows.len() {
            return Err(illegalArgument("Allele count must match the source matrix"));
        }
        let reference = rows[refIndex];
        let homRefLogLikelihood = reference.iter().fold(0., |s, x| s + x);
        let mut result = PerAlleleCollection::new(Type::ALT_ONLY);
        for (a, allele) in alleles.iter().enumerate() {
            if a == refIndex {
                continue;
            }
            let mut hetLogLikelihood = 0.;
            for (&r, &v) in reference.iter().zip(rows[a]) {
                hetLogLikelihood += logSumExpWith(&[r, v], ln)? - std::f64::consts::LN_2;
            }
            result.setAlt(allele, homRefLogLikelihood - hetLogLikelihood)?;
        }
        Ok(result)
    }
    fn getRefIndex(alleles: &[Allele]) -> HtsResult<usize> {
        alleles
            .iter()
            .position(Allele::isReference)
            .ok_or_else(|| illegalArgument("No ref allele found in likelihoods"))
    }
}

use ruhtsjdk::htsjdk::variant::{
    variantcontext::{VariantAttribute, VariantAttributes, VariantContext},
    vcf::VCFConstants,
};

impl SomaticGenotypingEngine {
    /// Germline resource records must be supplied in the original feature
    /// traversal order. The last valid match replaces earlier AF values.
    pub fn getGermlineAltAlleleFrequencies(
        allAlleles: &[Allele],
        germlineVCs: &[&VariantContext],
        afOfAllelesNotInGermlineResource: f64,
        warn: &mut impl FnMut(&str),
    ) -> HtsResult<Vec<f64>> {
        let Some(alts) = allAlleles.get(1..) else {
            return Err(illegalArgument(
                "allAlleles are empty -- there is not even a reference allele.",
            ));
        };
        let mut frequencies = vec![afOfAllelesNotInGermlineResource; alts.len()];
        for &vc in germlineVCs {
            let key = VCFConstants::ALLELE_FREQUENCY_KEY;
            if !vc.hasAttribute(key) {
                warn(&format!(
                    "Germline resource variant at {}:{} missing AF attribute",
                    vc.getContig(),
                    vc.getStart()
                ));
            }
            let indices = crate::gatk_variant_context_utils_native::alleleIndices(
                allAlleles,
                vc.getAlleles(),
            )?;
            let afs = crate::mutect2_engine_native::getAttributeAsDoubleList(
                vc,
                key,
                afOfAllelesNotInGermlineResource,
            )?;
            if afs.len() != vc.getAlternateAlleles().len() {
                continue;
            }
            for (frequency, index) in frequencies.iter_mut().zip(indices.into_iter().skip(1)) {
                if let Some(i) = index {
                    let alt = i.checked_sub(1).ok_or_else(|| {
                        exception(
                            "java.lang.IndexOutOfBoundsException",
                            format!("Index -1 out of bounds for length {}", afs.len()),
                        )
                    })?;
                    *frequency = afs[alt];
                }
            }
        }
        Ok(frequencies)
    }
    pub fn getNegativeLogPopulationAFAnnotation(
        germlineResourceVariants: &[&VariantContext],
        allAlleles: &[Allele],
        afOfAllelesNotInGermlineResource: f64,
        warn: &mut impl FnMut(&str),
    ) -> HtsResult<VariantAttributes> {
        use crate::{gatk_vcf_constants::POPULATION_AF_KEY, math_utils_native::reciprocalEstimate};
        use rupicard_jdk::java::lang::math::log10_with_reciprocal;
        let mut afs = Self::getGermlineAltAlleleFrequencies(
            allAlleles,
            germlineResourceVariants,
            afOfAllelesNotInGermlineResource,
            warn,
        )?;
        for x in &mut afs {
            *x = -log10_with_reciprocal(*x, reciprocalEstimate);
        }
        let mut result = VariantAttributes::new();
        result.insert(POPULATION_AF_KEY.to_owned(), VariantAttribute::Doubles(afs));
        Ok(result)
    }
}

use crate::{allele_likelihoods_native::MarginalizedEvidence, fragment::Fragment};
use std::borrow::Cow;

/// Read-only projection for the two Mutect2 call-site matrices. For a single
/// sample the marginal already has the exact row and column order required.
pub struct CombinedLikelihoodMatrix<'sample, 'group, 'read> {
    evidence: Cow<'sample, [&'group Fragment<'read>]>,
    rows: Cow<'sample, [Vec<f64>]>,
}

impl<'group, 'read> CombinedLikelihoodMatrix<'_, 'group, 'read> {
    pub fn evidence(&self) -> &[&'group Fragment<'read>] {
        &self.evidence
    }

    pub fn borrowedRows(&self) -> Vec<&[f64]> {
        self.rows.iter().map(Vec::as_slice).collect()
    }
}

impl SomaticGenotypingEngine {
    /// All samples here were marginalized using the same ordered allele map.
    /// A missing normal sample set has one empty row per tumor allele.
    pub fn combinedLikelihoodMatrix<'sample, 'group, 'read>(
        matrices: &[&'sample MarginalizedEvidence<'group, 'read>],
        alleleList: &[Allele],
    ) -> HtsResult<CombinedLikelihoodMatrix<'sample, 'group, 'read>> {
        if matrices.iter().any(|m| m.rows().len() != alleleList.len()) {
            return Err(illegalArgument("Allele count must match the source matrix"));
        }
        if let [single] = matrices {
            return Ok(CombinedLikelihoodMatrix {
                evidence: Cow::Borrowed(single.evidence()),
                rows: Cow::Borrowed(single.rows()),
            });
        }
        let count = matrices.iter().try_fold(0usize, |sum, m| {
            sum.checked_add(m.evidence().len())
                .filter(|&n| n <= i32::MAX as usize)
                .ok_or_else(|| {
                    exception(
                        "java.lang.OutOfMemoryError",
                        "Required array size too large",
                    )
                })
        })?;
        let mut evidence = Vec::with_capacity(count);
        let mut rows: Vec<_> = (0..alleleList.len())
            .map(|_| Vec::with_capacity(count))
            .collect();
        for matrix in matrices {
            evidence.extend_from_slice(matrix.evidence());
            for (row, source) in rows.iter_mut().zip(matrix.rows()) {
                row.extend_from_slice(source);
            }
        }
        Ok(CombinedLikelihoodMatrix {
            evidence: Cow::Owned(evidence),
            rows: Cow::Owned(rows),
        })
    }
}

use ruhtsjdk::htsjdk::variant::variantcontext::{Genotype, GenotypeBuilder};

/// The likelihood columns and evidence identifiers must remain in the same order.
pub struct SomaticSample<'a, E> {
    pub name: &'a str,
    pub normal: bool,
    pub matrix: LikelihoodMatrix<'a>,
    pub evidence: &'a [E],
}

impl SomaticGenotypingEngine {
    /// Project each sample to the alleles emitted at the site before computing
    /// depths and posterior fractions. The AF prior is flat even for minAF > 0.
    pub fn addGenotypes<E>(
        samples: &[SomaticSample<'_, E>],
        original: &[Allele],
        emitted: &[Allele],
    ) -> HtsResult<Vec<Genotype>> {
        use crate::{
            gatk_vcf_constants::ALLELE_FRACTION_KEY, math_utils_native::normalizeSumToOne,
            somatic_likelihoods_engine::alleleFractionsPosterior,
            variant_walker_base_native::internal,
        };
        let reference = &emitted[Self::getRefIndex(emitted)?];
        samples
            .iter()
            .map(|s| {
                let subset = SubsettedLikelihoodMatrix::new(
                    s.matrix,
                    original,
                    s.evidence,
                    emitted.to_vec(),
                )?;
                let rows = subset.borrowedRows();
                let matrix = LikelihoodMatrix::new(&rows, subset.evidenceCount())
                    .map_err(illegalArgument)?;
                let counts = Self::getEffectiveCounts(matrix)?;
                let prior = vec![1.0; emitted.len()];
                let mut posterior = if matrix.evidenceCount() == 0 {
                    prior
                } else {
                    alleleFractionsPosterior(matrix, &prior, None)?
                };
                normalizeSumToOne(&mut posterior)?;
                let alleles = if s.normal {
                    vec![reference.clone(); 2]
                } else {
                    emitted.to_vec()
                };
                let mut builder = GenotypeBuilder::withAlleles(s.name, alleles);
                builder.AD(counts
                    .into_iter()
                    .map(crate::math_utils::fastRound)
                    .collect::<Vec<_>>());
                builder
                    .attribute(
                        ALLELE_FRACTION_KEY,
                        VariantAttribute::Doubles(posterior[1..].to_vec()),
                    )
                    .map_err(internal)?;
                Ok(builder.make())
            })
            .collect()
    }
}

#[cfg(test)]
mod genotype_tests {
    use super::*;
    #[test]
    fn subsets_before_rounding_depths_and_uses_hom_ref_for_normal() {
        let alleles = [
            Allele::createByte(b'A', true).unwrap(),
            Allele::createByte(b'C', false).unwrap(),
            Allele::createByte(b'T', false).unwrap(),
        ];
        // The first two scores give a count one float below 0.5. FastMath
        // adds 0.5 before flooring. f64::round would produce two zeroes.
        let rows: [&[f64]; 3] = [&[-3.125], &[-3.125], &[-4.]];
        let matrix = LikelihoodMatrix::new(&rows, 1).unwrap();
        let samples = [
            SomaticSample {
                name: "N0",
                normal: true,
                matrix,
                evidence: &[0],
            },
            SomaticSample {
                name: "T0",
                normal: false,
                matrix,
                evidence: &[0],
            },
        ];
        let gs = SomaticGenotypingEngine::addGenotypes(&samples, &alleles, &alleles[..2]).unwrap();
        assert_eq!(gs.len(), 2);
        assert_eq!(
            gs[0].getAlleles(),
            &[alleles[0].clone(), alleles[0].clone()]
        );
        assert_eq!(gs[1].getAlleles(), &alleles[..2]);
        for g in gs {
            assert_eq!(g.getAD().unwrap(), &[1, 1]);
            assert!(
                matches!(g.getExtendedAttribute("AF"), Some(VariantAttribute::Doubles(v)) if v.as_slice()==[0.5])
            );
        }
    }
    #[test]
    fn empty_sample_has_flat_prior_and_no_depths() {
        let alleles = [
            Allele::createByte(b'A', true).unwrap(),
            Allele::NON_REF_ALLELE,
        ];
        let rows: [&[f64]; 2] = [&[], &[]];
        let sample = SomaticSample::<usize> {
            name: "T1",
            normal: false,
            matrix: LikelihoodMatrix::new(&rows, 0).unwrap(),
            evidence: &[],
        };
        let gs = SomaticGenotypingEngine::addGenotypes(&[sample], &alleles, &alleles).unwrap();
        assert_eq!(gs[0].getAD().unwrap(), &[0, 0]);
        assert!(
            matches!(gs[0].getExtendedAttribute("AF"),Some(VariantAttribute::Doubles(v)) if v.as_slice()==[0.5])
        );
    }
}

#[path = "SomaticGenotypingEngine/call_mutations.rs"]
mod call_mutations;
pub use call_mutations::SomaticRegion;
