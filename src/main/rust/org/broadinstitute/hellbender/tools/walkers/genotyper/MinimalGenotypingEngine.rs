//! MinimalGenotypingEngine entry point and caller policy on the shared Rust
//! engine. Its per-contig state is owned by the existing GenotypingEngine.
use super::{
    AFCalculationResult, Allele, AlleleFrequencyCalculator, GenotypingArguments,
    GenotypingEngine, HtsResult, OutputAlleleSubset, VariantContext,
};

impl GenotypingEngine {
    fn forceKeepAllele(&self, _allele: &Allele) -> bool {
        self.annotateAllSitesWithPLs
    }

    pub(super) fn callSourceString(&self) -> &'static str {
        "UG_call"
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
            None,
        )
    }

    pub fn calculateOutputAlleleSubset<'a>(
        &self,
        result: &AFCalculationResult<'a>,
        contig: &str,
        start: i32,
    ) -> HtsResult<OutputAlleleSubset<'a>> {
        self.calculateOutputAlleleSubsetWithPolicy(result, contig, start, |allele| self.forceKeepAllele(allele))
    }
}
