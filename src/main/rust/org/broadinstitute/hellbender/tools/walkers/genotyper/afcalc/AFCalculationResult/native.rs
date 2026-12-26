//! Per-site allele counts and posterior probabilities in alternate allele order.
#![allow(non_snake_case)]
use crate::failure::{Failure, HtsResult};
use ruhtsjdk::htsjdk::variant::variantcontext::Allele;

pub struct AFCalculationResult<'a> {
    pub(crate) exp: fn(f64) -> f64,
    pub(crate) allelesUsedInGenotyping: &'a [Allele],
    pub(crate) alleleCountsOfMLE: Vec<i32>,
    pub(crate) log10PosteriorOfNoVariant: f64,
    pub(crate) log10pRefByAllele: Vec<f64>,
}

impl<'a> AFCalculationResult<'a> {
    pub fn getAllelesUsedInGenotyping(&self) -> &'a [Allele] {
        self.allelesUsedInGenotyping
    }
    pub fn getAlleleCountsOfMLE(&self) -> &[i32] {
        &self.alleleCountsOfMLE
    }
    pub fn log10ProbOnlyRefAlleleExists(&self) -> f64 {
        self.log10PosteriorOfNoVariant
    }
    pub fn log10ProbVariantPresent(&self) -> f64 {
        crate::math_utils_native::log10OneMinusPow10(self.log10PosteriorOfNoVariant, self.exp)
    }
    fn altIndex(&self, allele: &Allele) -> Option<usize> {
        self.allelesUsedInGenotyping[1..]
            .iter()
            .position(|a| a == allele)
    }
    pub fn getAlleleCountAtMLE(&self, allele: &Allele) -> HtsResult<i32> {
        if allele.isReference() {
            return Err(Failure(3, format!("java.lang.IllegalStateException: Cannot get the alt allele index for reference allele {allele}")));
        }
        self.altIndex(allele).map(|i| self.alleleCountsOfMLE[i]).ok_or_else(|| {
            let list = self.allelesUsedInGenotyping.iter().map(ToString::to_string).collect::<Vec<_>>().join(", ");
            Failure(3, format!("java.lang.IllegalArgumentException: could not find allele {allele} in [{list}]"))
        })
    }
    pub fn getLog10PosteriorOfAlleleAbsent(&self, allele: &Allele) -> HtsResult<f64> {
        self.altIndex(allele)
            .map(|i| self.log10pRefByAllele[i])
            .ok_or_else(|| {
                Failure(
                    3,
                    format!("java.lang.IllegalArgumentException: Unknown allele {allele}"),
                )
            })
    }
    pub fn passesThreshold(
        &self,
        allele: &Allele,
        phredScaleQualThreshold: f64,
    ) -> HtsResult<bool> {
        let index = self.altIndex(allele).ok_or_else(|| {
            Failure(
                3,
                format!("java.lang.IllegalArgumentException: Unknown allele {allele}"),
            )
        })?;
        self.passesThresholdAt(index, phredScaleQualThreshold)
    }
    pub(crate) fn passesThresholdAt(
        &self,
        index: usize,
        phredScaleQualThreshold: f64,
    ) -> HtsResult<bool> {
        let absent = self.log10pRefByAllele[index];
        if !(phredScaleQualThreshold >= 0.0) {
            return Err(Failure(3, format!("java.lang.IllegalArgumentException: qual must be >= 0.0 but got {phredScaleQualThreshold}")));
        }
        Ok(absent + 1e-10 < phredScaleQualThreshold * -0.1)
    }
}
