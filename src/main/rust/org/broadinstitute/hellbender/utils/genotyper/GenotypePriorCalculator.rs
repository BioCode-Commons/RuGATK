//! Unnormalized log10 priors in HTSJDK genotype order.
#![allow(non_snake_case)]
use crate::{
    dragstr_params::DragstrParams,
    failure::{Failure, HtsResult},
    genotype_allele_counts::GenotypeAlleleCounts,
};
#[cfg(feature = "htsjdk-jni")]
use crate::{
    genotype_calculation_argument_collection::GenotypeCalculationArgumentCollection,
    instance_method::invoke, natural_log_utils::unary, reference_types::text,
};
#[cfg(feature = "htsjdk-jni")]
use jni::{
    objects::{JDoubleArray, JObject},
    JNIEnv,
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
#[cfg(feature = "htsjdk-jni")]
fn max(env: &mut JNIEnv, a: f64, b: f64) -> HtsResult<f64> {
    Ok(env
        .call_static_method("java/lang/Math", "max", "(DD)D", &[a.into(), b.into()])?
        .d()?)
}
#[cfg(feature = "htsjdk-jni")]
impl GenotypePriorCalculator {
    fn new(
        env: &mut JNIEnv,
        snpHet: f64,
        snpHom: f64,
        indelHet: f64,
        indelHom: f64,
        otherHet: f64,
        otherHom: f64,
    ) -> HtsResult<Self> {
        let normalization = unary(env, "log10", 3.0)?;
        let hetValues = [0., snpHet - normalization, indelHet, otherHet];
        let homValues = [0., snpHom - normalization, indelHom, otherHom];
        let mut diffValues = [0.; 4];
        env.with_local_frame(8, |env| -> HtsResult<()> {
            let hom = env.new_double_array(4)?;
            let het = env.new_double_array(4)?;
            env.set_double_array_region(&hom, 0, &homValues)?;
            env.set_double_array_region(&het, 0, &hetValues)?;
            let result = env
                .call_static_method(
                    "org/apache/commons/math3/util/MathArrays",
                    "ebeSubtract",
                    "([D[D)[D",
                    &[(&hom).into(), (&het).into()],
                )?
                .l()?;
            env.get_double_array_region(JDoubleArray::from(result), 0, &mut diffValues)?;
            Ok(())
        })?;
        Ok(Self {
            hetValues,
            homValues,
            diffValues,
        })
    }
    pub fn givenHetToHomRatio(
        env: &mut JNIEnv,
        snp: f64,
        indel: f64,
        other: f64,
        hetHomRatio: f64,
    ) -> HtsResult<Self> {
        let ratio = unary(env, "log10", hetHomRatio)?;
        Self::new(
            env,
            snp,
            snp - ratio,
            indel,
            indel - ratio,
            other,
            other - ratio,
        )
    }
    pub fn givenDragstrParams(
        env: &mut JNIEnv,
        params: &DragstrParams,
        period: i32,
        repeats: i32,
        snpHeterozygosity: f64,
        hetHomRatio: f64,
    ) -> HtsResult<Self> {
        let indel = -0.1 * params.api(period, repeats)?;
        let other = max(env, snpHeterozygosity, indel)?;
        Self::givenHetToHomRatio(env, snpHeterozygosity, indel, other, hetHomRatio)
    }
    pub fn assumingHW(env: &mut JNIEnv, snp: f64, indel: f64) -> HtsResult<Self> {
        // Both ParamUtils checks in 4.7.0.0 inspect the SNP value.
        if snp > 0.0 || snp.is_nan() {
            return Err(invalid("snp-het in log10 scale must be 0 or a negative"));
        }
        let other = max(env, snp, indel)?;
        Self::new(env, snp, snp * 2., indel, indel * 2., other, other * 2.)
    }
    pub fn assumingHWFromArgs(
        env: &mut JNIEnv,
        args: &GenotypeCalculationArgumentCollection,
    ) -> HtsResult<Self> {
        let snp = args
            .snpHeterozygosity
            .ok_or_else(|| Failure(3, "java.lang.NullPointerException".into()))?;
        let snp = unary(env, "log10", snp)?;
        let indel = unary(env, "log10", args.indelHeterozygosity)?;
        Self::assumingHW(env, snp, indel)
    }
    pub fn getLog10Priors(
        &self,
        env: &mut JNIEnv,
        ploidy: i32,
        alleles: &JObject,
    ) -> HtsResult<Vec<f64>> {
        let types = Self::calculateAlleleTypes(env, alleles)?;
        // Use the caller's JVM for the Commons Math genotype count.
        let limit = crate::genotype_index_calculator::in_process::genotypeCount(
            env,
            ploidy,
            types.len() as i32,
        )
        .map_err(|m| Failure(3, m))?;
        Ok(self.priors(ploidy, &types, limit))
    }
    fn calculateAlleleTypes(env: &mut JNIEnv, alleles: &JObject) -> HtsResult<Vec<usize>> {
        if alleles.is_null() {
            return Err(invalid("Null object is not allowed here."));
        }
        let n = invoke!(env, alleles, "size", "()I", &[])?.i()?;
        if n == 0 {
            return Err(invalid("the input allele list cannot empty"));
        }
        let mut refLen = 0;
        let mut types = Vec::with_capacity(n as usize);
        for i in 0..n {
            let t = env.with_local_frame(12, |env| -> HtsResult<AlleleType> {
                let a = invoke!(env, alleles, "get", "(I)Ljava/lang/Object;", &[i.into()])?.l()?;
                if a.is_null() {
                    return Err(if i == 0 {
                        invalid("the reference allele cannot be null")
                    } else {
                        Failure(3, "java.lang.NullPointerException".into())
                    });
                }
                if invoke!(env, &a, "isReference", "()Z", &[])?.z()? {
                    if i == 0 {
                        refLen = invoke!(env, &a, "length", "()I", &[])?.i()?
                    }
                    return Ok(AlleleType::Ref);
                }
                if i == 0 {
                    return Err(invalid("the first allele must be a valid reference"));
                }
                if invoke!(env, &a, "isCalled", "()Z", &[])?.z()?
                    && !invoke!(env, &a, "isSymbolic", "()Z", &[])?.z()?
                {
                    return Ok(if invoke!(env, &a, "length", "()I", &[])?.i()? == refLen {
                        AlleleType::Snp
                    } else {
                        AlleleType::Indel
                    });
                }
                for field in ["SV_SIMPLE_INS", "SV_SIMPLE_DEL"] {
                    let symbolic = env
                        .get_static_field(
                            "htsjdk/variant/variantcontext/Allele",
                            field,
                            "Lhtsjdk/variant/variantcontext/Allele;",
                        )?
                        .l()?;
                    if invoke!(
                        env,
                        &a,
                        "equals",
                        "(Ljava/lang/Object;)Z",
                        &[(&symbolic).into()]
                    )?
                    .z()?
                    {
                        return Err(invalid(&format!(
                            "cannot handle symbolic indels: {}",
                            text(env, &a, "toString")?
                        )));
                    }
                }
                Ok(AlleleType::Other)
            })?;
            types.push(t as usize)
        }
        Ok(types)
    }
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

#[cfg(feature = "jvm-free")]
use crate::qual_quantizer::log10;
#[cfg(feature = "jvm-free")]
use ruhtsjdk::htsjdk::variant::variantcontext::Allele;
#[cfg(feature = "jvm-free")]
use rupicard_jdk::java::lang::math::max_f64;

#[cfg(feature = "jvm-free")]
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
