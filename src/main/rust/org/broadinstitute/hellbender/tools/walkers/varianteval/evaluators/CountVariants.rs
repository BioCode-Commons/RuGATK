use super::{
    evaluator::{inverseRate, rate, ratio},
    *,
};
use crate::annotation_utils_native::{formatDecimals, formatTwoDecimals as dec};
pub(super) const ANALYSIS: super::analysis::Analysis = super::analysis::Analysis {
    name: "",
    description: "Counts different classes of variants in the sample",
    fields: super::analysis::Fields::DataPoints(&[
        super::data_point::DataPoint::new("nProcessedLoci", "%d", "Number of processed loci"),
        super::data_point::DataPoint::new("nCalledLoci", "%d", "Number of called loci"),
        super::data_point::DataPoint::new("nRefLoci", "%d", "Number of reference loci"),
        super::data_point::DataPoint::new("nVariantLoci", "%d", "Number of variant loci"),
        super::data_point::DataPoint::new("variantRate", "%.8f", "Variants per loci rate"),
        super::data_point::DataPoint::new("variantRatePerBp", "%.8f", "Number of variants per base"),
        super::data_point::DataPoint::new("nSNPs", "%d", "Number of snp loci"),
        super::data_point::DataPoint::new("nMNPs", "%d", "Number of mnp loci"),
        super::data_point::DataPoint::new("nInsertions", "%d", "Number of insertions"),
        super::data_point::DataPoint::new("nDeletions", "%d", "Number of deletions"),
        super::data_point::DataPoint::new("nComplex", "%d", "Number of complex indels"),
        super::data_point::DataPoint::new("nSymbolic", "%d", "Number of symbolic events"),
        super::data_point::DataPoint::new("nMixed", "%d", "Number of mixed loci (loci that can't be classified as a SNP, Indel or MNP)"),
        super::data_point::DataPoint::new("nNoCalls", "%d", "Number of no calls loci"),
        super::data_point::DataPoint::new("nHets", "%d", "Number of het loci"),
        super::data_point::DataPoint::new("nHomRef", "%d", "Number of hom ref loci"),
        super::data_point::DataPoint::new("nHomVar", "%d", "Number of hom var loci"),
        super::data_point::DataPoint::new("nSingletons", "%d", "Number of singletons"),
        super::data_point::DataPoint::new("nHomDerived", "%d", "Number of derived homozygotes"),
        super::data_point::DataPoint::new("heterozygosity", "%.2e", "heterozygosity per locus rate"),
        super::data_point::DataPoint::new("heterozygosityPerBp", "%.2f", "heterozygosity per base pair"),
        super::data_point::DataPoint::new("hetHomRatio", "%.2f", "heterozygosity to homozygosity ratio"),
        super::data_point::DataPoint::new("indelRate", "%.2e", "indel rate (insertion count + deletion count)"),
        super::data_point::DataPoint::new("indelRatePerBp", "%.2f", "indel rate per base pair"),
        super::data_point::DataPoint::new("insertionDeletionRatio", "%.2f", "insertion  to deletion ratio"),
    ]),
};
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
