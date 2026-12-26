use super::{
    evaluator::{inverseRate, rate, ratio},
    *,
};
use crate::annotation_utils_native::{formatDecimals, formatTwoDecimals as dec};
pub(super) const COLUMNS: &[(&str, &str)] = &[
    ("nProcessedLoci", "%d"),
    ("nCalledLoci", "%d"),
    ("nRefLoci", "%d"),
    ("nVariantLoci", "%d"),
    ("variantRate", "%.8f"),
    ("variantRatePerBp", "%.8f"),
    ("nSNPs", "%d"),
    ("nMNPs", "%d"),
    ("nInsertions", "%d"),
    ("nDeletions", "%d"),
    ("nComplex", "%d"),
    ("nSymbolic", "%d"),
    ("nMixed", "%d"),
    ("nNoCalls", "%d"),
    ("nHets", "%d"),
    ("nHomRef", "%d"),
    ("nHomVar", "%d"),
    ("nSingletons", "%d"),
    ("nHomDerived", "%d"),
    ("heterozygosity", "%.2e"),
    ("heterozygosityPerBp", "%.2f"),
    ("hetHomRatio", "%.2f"),
    ("indelRate", "%.2e"),
    ("indelRatePerBp", "%.2f"),
    ("insertionDeletionRatio", "%.2f"),
];
#[derive(Default)]
pub(super) struct CountVariants {
    nCalledLoci: i64,
    nRefLoci: i64,
    nVariantLoci: i64,
    pub nSNPs: i64,
    nMNPs: i64,
    nInsertions: i64,
    nDeletions: i64,
    nComplex: i64,
    nSymbolic: i64,
    nMixed: i64,
    nNoCalls: i64,
    nHets: i64,
    nHomRef: i64,
    nHomVar: i64,
    nSingletons: i64,
    nHomDerived: i64,
}
impl CountVariants {
    pub fn update1(&mut self, vc: &VC, singleton: bool, keepAC0: bool) -> HtsResult<()> {
        use VariantType::*;
        self.nCalledLoci += 1;
        if !keepAC0 && vc.isMonomorphicInSamples().map_err(user)? {
            self.nRefLoci += 1;
        } else {
            match vc.getType() {
                NO_VARIATION => (),
                SNP | MNP => {
                    self.nVariantLoci += 1;
                    if vc.isSNP() {
                        self.nSNPs += 1;
                    } else {
                        self.nMNPs += 1;
                    }
                    if singleton {
                        self.nSingletons += 1;
                    }
                }
                INDEL => {
                    self.nVariantLoci += 1;
                    if vc.isSimpleInsertion() {
                        self.nInsertions += 1;
                    } else if vc.isSimpleDeletion() {
                        self.nDeletions += 1;
                    } else {
                        self.nComplex += 1;
                    }
                }
                MIXED => {
                    self.nVariantLoci += 1;
                    self.nMixed += 1;
                }
                SYMBOLIC => self.nSymbolic += 1,
            }
        }
        let homRef = i64::from(vc.getHomRefCount().map_err(user)?);
        let homVar = i64::from(vc.getHomVarCount().map_err(user)?);
        self.nNoCalls += i64::from(vc.getNoCallCount().map_err(user)?);
        self.nHets += i64::from(vc.getHetCount().map_err(user)?);
        self.nHomRef += homRef;
        self.nHomVar += homVar;
        if let (Some(aa), Some(alt)) = (
            vc.getAttributeAsString("ANCESTRALALLELE", None),
            vc.getAlternateAlleles().first(),
        ) {
            if !vc
                .getReference()
                .getBases()
                .eq_ignore_ascii_case(aa.as_bytes())
            {
                self.nHomDerived += homRef;
            }
            if !alt.getBases().eq_ignore_ascii_case(aa.as_bytes()) {
                self.nHomDerived += homVar;
            }
        }
        Ok(())
    }
    pub fn insertionDeletionRatio(&self) -> f64 {
        ratio(self.nInsertions, self.nDeletions)
    }
    pub fn finalizeEvaluation(&self, processed: i64) -> Vec<String> {
        let indels = self.nInsertions + self.nDeletions + self.nComplex;
        let mut values = vec![
            processed.to_string(),
            self.nCalledLoci.to_string(),
            self.nRefLoci.to_string(),
            self.nVariantLoci.to_string(),
            formatDecimals::<8>(rate(self.nVariantLoci, processed)),
            formatDecimals::<8>(inverseRate(self.nVariantLoci, processed)),
        ];
        values.extend(
            [
                self.nSNPs,
                self.nMNPs,
                self.nInsertions,
                self.nDeletions,
                self.nComplex,
                self.nSymbolic,
                self.nMixed,
                self.nNoCalls,
                self.nHets,
                self.nHomRef,
                self.nHomVar,
                self.nSingletons,
                self.nHomDerived,
            ]
            .map(|n| n.to_string()),
        );
        values.extend([
            writer::scientific(rate(self.nHets, processed)),
            dec(inverseRate(self.nHets, processed)),
            dec(ratio(self.nHets, self.nHomVar)),
            writer::scientific(rate(indels, processed)),
            dec(inverseRate(indels, processed)),
            dec(self.insertionDeletionRatio()),
        ]);
        values
    }
}
