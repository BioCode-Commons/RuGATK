//! Unnormalized log10 priors in HTSJDK genotype order.
#![allow(non_snake_case)]
use crate::{
    dragstr_params::DragstrParams,
    failure::{Failure, HtsResult},
    genotype_allele_counts::GenotypeAlleleCounts,
};

enum AlleleType {
    Ref,
    Snp,
    Indel,
    Other,
}

pub struct GenotypePriorCalculator {
    hetValues: [f64; 4],
    homValues: [f64; 4],
    diffValues: [f64; 4],
}
fn invalid(msg: &str) -> Failure {
    Failure(3, format!("java.lang.IllegalArgumentException: {msg}"))
}

impl GenotypePriorCalculator {
    fn priors(&self, ploidy: i32, types: &[usize], limit: i32) -> Vec<f64> {
        let mut gac = GenotypeAlleleCounts::first(ploidy as u32);
        let mut result = vec![0.; limit as usize];
        for prior in result.iter_mut().skip(1) {
            gac.increase();
            *prior = gac.sumOverAlleleIndicesAndCounts(|allele, count| {
                let t = types[allele as usize];
                if count == 2 {
                    self.homValues[t]
                } else {
                    self.hetValues[t] + self.diffValues[t] * f64::from(count - 1)
                }
            });
        }
        result
    }
}

use crate::qual_quantizer::log10;
use ruhtsjdk::htsjdk::variant::variantcontext::Allele;
use rupicard_jdk::java::lang::math::max_f64;

impl GenotypePriorCalculator {
    fn new(
        snpHet: f64,
        snpHom: f64,
        indelHet: f64,
        indelHom: f64,
        otherHet: f64,
        otherHom: f64,
    ) -> Self {
        // GATK normalizes only SNPs, once per allele. Both subtraction
        // steps matter: homValues - hetValues need not equal -log10Ratio.
        static LOG10_SNP_NORMALIZATION_CONSTANT: std::sync::LazyLock<f64> =
            std::sync::LazyLock::new(|| log10(3.0));
        let normalization = *LOG10_SNP_NORMALIZATION_CONSTANT;
        let hetValues = [0., snpHet - normalization, indelHet, otherHet];
        let homValues = [0., snpHom - normalization, indelHom, otherHom];
        let diffValues = std::array::from_fn(|i| homValues[i] - hetValues[i]);
        Self {
            hetValues,
            homValues,
            diffValues,
        }
    }

    pub fn givenHetToHomRatio(
        log10SnpHet: f64,
        log10IndelHet: f64,
        log10OtherHet: f64,
        hetHomRatio: f64,
    ) -> Self {
        let log10Ratio = log10(hetHomRatio);
        Self::new(
            log10SnpHet,
            log10SnpHet - log10Ratio,
            log10IndelHet,
            log10IndelHet - log10Ratio,
            log10OtherHet,
            log10OtherHet - log10Ratio,
        )
    }

    pub fn givenDragstrParams(
        params: &DragstrParams,
        period: i32,
        repeats: i32,
        snpHeterozygosity: f64,
        hetHomRatio: f64,
    ) -> HtsResult<Self> {
        let indelHet = -0.1 * params.api(period, repeats)?;
        let otherHet = max_f64(snpHeterozygosity, indelHet);
        Ok(Self::givenHetToHomRatio(
            snpHeterozygosity,
            indelHet,
            otherHet,
            hetHomRatio,
        ))
    }

    pub fn assumingHW(snpHet: f64, indelHet: f64) -> HtsResult<Self> {
        // GATK 4.7.0.0 checks the SNP value twice, including the indel check.
        if snpHet > 0.0 || snpHet.is_nan() {
            return Err(invalid("snp-het in log10 scale must be 0 or a negative"));
        }
        let otherHet = max_f64(snpHet, indelHet);
        Ok(Self::new(
            snpHet,
            snpHet * 2.,
            indelHet,
            indelHet * 2.,
            otherHet,
            otherHet * 2.,
        ))
    }

    /// The two untransformed fields of GenotypeCalculationArgumentCollection.
    pub fn assumingHWFromArgs(
        snpHeterozygosity: Option<f64>,
        indelHeterozygosity: f64,
    ) -> HtsResult<Self> {
        let snp =
            snpHeterozygosity.ok_or_else(|| Failure(3, "java.lang.NullPointerException".into()))?;
        Self::assumingHW(log10(snp), log10(indelHeterozygosity))
    }

    pub fn getLog10Priors(&self, ploidy: i32, alleles: &[Allele]) -> HtsResult<Vec<f64>> {
        let types = Self::calculateAlleleTypes(alleles)?;
        let count = i32::try_from(types.len())
            .map_err(|_| invalid("allele count exceeds the Java int range"))?;
        let limit = crate::genotype_index_calculator::native::genotypeCount(ploidy, count)
            .map_err(|message| Failure(3,message))?;
        Ok(self.priors(ploidy, &types, limit))
    }

    fn calculateAlleleTypes(alleles: &[Allele]) -> HtsResult<Vec<usize>> {
        let reference = alleles
            .first()
            .ok_or_else(|| invalid("the input allele list cannot empty"))?;
        if !reference.isReference() {
            return Err(invalid("the first allele must be a valid reference"));
        }
        let referenceLength = reference.length();
        let mut types = Vec::with_capacity(alleles.len());
        for allele in alleles {
            let ty = if allele.isReference() {
                AlleleType::Ref
            } else if allele.isCalled() && !allele.isSymbolic() {
                if allele.length() == referenceLength {
                    AlleleType::Snp
                } else {
                    AlleleType::Indel
                }
            } else if allele.equals(&Allele::SV_SIMPLE_INS) || allele.equals(&Allele::SV_SIMPLE_DEL)
            {
                return Err(invalid(&format!(
                    "cannot handle symbolic indels: {}",
                    allele.toString()
                )));
            } else {
                AlleleType::Other
            };
            types.push(ty as usize);
        }
        Ok(types)
    }
}
