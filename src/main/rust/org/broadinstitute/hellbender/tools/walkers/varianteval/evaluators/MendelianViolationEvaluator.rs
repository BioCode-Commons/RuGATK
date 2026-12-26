//! MendelianViolationEvaluator.update1 and its ordered GATKReport data points.
use super::*;
use crate::{
    mendelian_violation::{classifyFamily, FamilyCall},
    sample_db::Trio,
};
use ruhtsjdk::htsjdk::variant::variantcontext::Genotype;

macro_rules! data_points {
    ($($name:ident => $description:literal),+ $(,)?) => {
        pub(super) const ANALYSIS: super::analysis::Analysis = super::analysis::Analysis {
            name: "Mendelian Violation Evaluator",
            description: "Mendelian Violation Evaluator",
            fields: super::analysis::Fields::DataPoints(&[$(super::data_point::DataPoint::new(stringify!($name), "%d", $description)),+]),
        };
        #[derive(Default)]
        pub(super) struct MendelianViolationEvaluator {
            $($name: i64),+
        }
        impl MendelianViolationEvaluator {
            pub fn finalizeEvaluation(&self) -> Vec<String> {
                vec![$(self.$name.to_string()),+]
            }
        }
    }
}

data_points! {
    nVariants => "Number of variants found with at least one family having genotypes",
    nSkipped => "Number of variants found with no family having genotypes -- these sites do not count in the nNoCall",
    nFamCalled => "Number of variants x families called (no missing genotype or lowqual)",
    nVarFamCalled => "Number of variants x families called (no missing genotype or lowqual) that contain at least one var allele.",
    nLowQual => "Number of variants x families discarded as low quality",
    nNoCall => "Number of variants x families discarded as no call",
    nLociViolations => "Number of loci with mendelian violations",
    nViolations => "Number of mendelian violations found",
    mvRefRef_Var => "Number of mendelian violations of the type HOM_REF/HOM_REF -> HOM_VAR",
    mvRefRef_Het => "Number of mendelian violations of the type HOM_REF/HOM_REF -> HET",
    mvRefHet_Var => "Number of mendelian violations of the type HOM_REF/HET -> HOM_VAR",
    mvRefVar_Var => "Number of mendelian violations of the type HOM_REF/HOM_VAR -> HOM_VAR",
    mvRefVar_Ref => "Number of mendelian violations of the type HOM_REF/HOM_VAR -> HOM_REF",
    mvVarHet_Ref => "Number of mendelian violations of the type HOM_VAR/HET -> HOM_REF",
    mvVarVar_Ref => "Number of mendelian violations of the type HOM_VAR/HOM_VAR -> HOM_REF",
    mvVarVar_Het => "Number of mendelian violations of the type HOM_VAR/HOM_VAR -> HET",
    HomRefHomRef_HomRef => "Number of HomRef/HomRef/HomRef trios",
    HetHet_Het => "Number of Het/Het/Het trios",
    HetHet_HomRef => "Number of Het/Het/HomRef trios",
    HetHet_HomVar => "Number of Het/Het/HomVar trios",
    HomVarHomVar_HomVar => "Number of HomVar/HomVar/HomVar trios",
    HomRefHomVAR_Het => "Number of HomRef/HomVar/Het trios",
    HetHet_inheritedRef => "Number of ref alleles inherited from het/het parents",
    HetHet_inheritedVar => "Number of var alleles inherited from het/het parents",
    HomRefHet_inheritedRef => "Number of ref alleles inherited from homRef/het parents",
    HomRefHet_inheritedVar => "Number of var alleles inherited from homRef/het parents",
    HomVarHet_inheritedRef => "Number of ref alleles inherited from homVar/het parents",
    HomVarHet_inheritedVar => "Number of var alleles inherited from homVar/het parents",
}

const REF: usize = 0;
const HET: usize = 1;
const VAR: usize = 2;

fn genotypeType(call: &Genotype) -> Option<usize> {
    if call.isHomRef() { Some(REF) }
    else if call.isHet() { Some(HET) }
    else if call.isHomVar() { Some(VAR) }
    else { None }
}

impl MendelianViolationEvaluator {
    pub fn update1(&mut self, vc: &VC, trios: &[Trio], threshold: f64) -> HtsResult<()> {
        if !vc.isBiallelic() || !vc.hasGenotypes() { return Ok(()); }
        let mut inheritance = [[[0i64; 3]; 3]; 3];
        let (mut familyCalled, mut varFamilyCalled, mut violations, mut noCall, mut lowQual) = (0, 0, 0, 0, 0);
        for trio in trios {
            match classifyFamily(vc, trio, threshold, false)? {
                FamilyCall::Missing => continue,
                FamilyCall::NoCall => noCall += 1,
                FamilyCall::LowQual => lowQual += 1,
                FamilyCall::Called { mom, dad, child, violation } => {
                    familyCalled += 1;
                    if !mom.isHomRef() || !dad.isHomRef() || !child.isHomRef() {
                        varFamilyCalled += 1;
                    }
                    violations += i64::from(violation);
                    // Only HOM_REF, HET and HOM_VAR are read by the report.
                    if let (Some(m), Some(d), Some(c)) =
                        (genotypeType(mom), genotypeType(dad), genotypeType(child)) {
                        inheritance[m][d][c] += 1;
                    }
                }
            }
        }

        let get = |a: usize, b: usize, c: usize| {
            let count = inheritance[a][b][c];
            if a == b { count } else { count + inheritance[b][a][c] }
        };
        if violations > 0 {
            self.nLociViolations += 1;
            self.nViolations += violations;
            self.mvRefRef_Var += get(REF, REF, VAR);
            self.mvRefRef_Het += get(REF, REF, HET);
            self.mvRefHet_Var += get(REF, HET, VAR);
            self.mvRefVar_Var += get(REF, VAR, VAR);
            self.mvRefVar_Ref += get(REF, VAR, REF);
            self.mvVarHet_Ref += get(VAR, HET, REF);
            self.mvVarVar_Ref += get(VAR, VAR, REF);
            self.mvVarVar_Het += get(VAR, VAR, HET);
        }
        self.HomRefHomRef_HomRef += get(REF, REF, REF);
        self.HetHet_Het += get(HET, HET, HET);
        self.HetHet_HomRef += get(HET, HET, REF);
        self.HetHet_HomVar += get(HET, HET, VAR);
        self.HomVarHomVar_HomVar += get(VAR, VAR, VAR);
        self.HomRefHomVAR_Het += get(REF, VAR, HET);
        self.HetHet_inheritedRef += get(HET, HET, HET) + 2 * get(HET, HET, REF);
        self.HetHet_inheritedVar += get(HET, HET, HET) + 2 * get(HET, HET, VAR);
        self.HomRefHet_inheritedRef += get(REF, HET, REF);
        self.HomRefHet_inheritedVar += get(REF, HET, HET);
        self.HomVarHet_inheritedRef += get(VAR, HET, HET);
        self.HomVarHet_inheritedVar += get(VAR, HET, VAR);
        // A site with no called or low-quality families increments nSkipped
        // and contributes nothing to nNoCall in GATK 4.7.0.0.
        if familyCalled > 0 || lowQual > 0 {
            self.nVariants += 1;
            self.nFamCalled += familyCalled;
            self.nLowQual += lowQual;
            self.nNoCall += noCall;
            self.nVarFamCalled += varFamilyCalled;
        } else {
            self.nSkipped += 1;
        }
        Ok(())
    }
}
