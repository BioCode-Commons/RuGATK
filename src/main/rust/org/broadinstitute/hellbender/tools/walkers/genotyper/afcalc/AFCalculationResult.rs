//! Result of allele-frequency inference. Preserve HTSJDK Allele equality
//! and encounter order, with the same defensive snapshots as GATK 4.7.
#![allow(non_snake_case)]
use crate::{instance_method::invoke, math_utils, quality_utils};
use jni::{
    errors::{Error, Result},
    objects::{AutoLocal, JObject, JString},
    JNIEnv,
};
const EPSILON: f64 = 1.0e-10;
pub struct AFCalculationResult<'j> {
    log10PosteriorOfNoVariant: f64,
    log10pRefByAllele: AutoLocal<'j, JObject<'j>>,
    alleleCountsOfMLE: Vec<i32>,
    allelesUsedInGenotyping: AutoLocal<'j, JObject<'j>>,
}
fn invalid<T>(env: &mut JNIEnv, message: impl AsRef<str>) -> Result<T> {
    env.throw_new("java/lang/IllegalArgumentException", message.as_ref())?;
    Err(Error::JavaException)
}
fn display(env: &mut JNIEnv, value: &JObject) -> Result<String> {
    let out = env
        .call_static_method(
            "java/lang/String",
            "valueOf",
            "(Ljava/lang/Object;)Ljava/lang/String;",
            &[value.into()],
        )?
        .l()?;
    let s = env.auto_local(JString::from(out));
    let text: String = env.get_string(&s)?.into();
    Ok(text)
}
fn format<'j>(env: &mut JNIEnv<'j>, pattern: &str, args: &[&JObject]) -> Result<JObject<'j>> {
    let fmt = env.new_string(pattern)?;
    let objects = env.new_object_array(args.len() as i32, "java/lang/Object", JObject::null())?;
    for (i, x) in args.iter().enumerate() {
        env.set_object_array_element(&objects, i as i32, *x)?;
    }
    env.call_static_method(
        "java/lang/String",
        "format",
        "(Ljava/lang/String;[Ljava/lang/Object;)Ljava/lang/String;",
        &[(&fmt).into(), (&objects).into()],
    )?
    .l()
}
fn boxed<'j>(env: &mut JNIEnv<'j>, value: f64) -> Result<JObject<'j>> {
    env.call_static_method(
        "java/lang/Double",
        "valueOf",
        "(D)Ljava/lang/Double;",
        &[value.into()],
    )?
    .l()
}
impl<'j> AFCalculationResult<'j> {
    pub fn new(
        env: &mut JNIEnv<'j>,
        alleleCountsOfMLE: Option<&[i32]>,
        allelesUsedInGenotyping: &JObject,
        log10PosteriorOfNoVariant: f64,
        log10pRefByAllele: &JObject,
    ) -> Result<Self> {
        let Some(counts) = alleleCountsOfMLE else {
            return invalid(env, "alleleCountsOfMLE cannot be null");
        };
        if log10pRefByAllele.is_null() {
            return invalid(env, "log10pRefByAllele cannot be null");
        }
        if allelesUsedInGenotyping.is_null() {
            return invalid(env, "allelesUsedInGenotyping cannot be null");
        }
        if !math_utils::isValidLog10Probability(log10PosteriorOfNoVariant) {
            return invalid(env, "log10 posterior must be a valid log probability");
        }
        if invoke!(env, allelesUsedInGenotyping, "isEmpty", "()Z", &[])?.z()? {
            let alleles = display(env, allelesUsedInGenotyping)?;
            return invalid(
                env,
                format!(
                    "allelesUsedInGenotyping must be non-null list of at least 1 value {alleles}"
                ),
            );
        }
        let size = invoke!(env, allelesUsedInGenotyping, "size", "()I", &[])?.i()?;
        if counts.len() as i64 != i64::from(size) - 1 {
            return invalid(
                env,
                format!(
                    "alleleCountsOfMLE.length {} != allelesUsedInGenotyping.size() {size}",
                    counts.len()
                ),
            );
        }
        if invoke!(env, log10pRefByAllele, "size", "()I", &[])?.i()? != size - 1 {
            let m = display(env, log10pRefByAllele)?;
            let a = display(env, allelesUsedInGenotyping)?;
            return invalid(env,format!("log10pRefByAllele has the wrong number of elements: log10pRefByAllele {m} but allelesUsedInGenotyping {a}"));
        }
        let keys = invoke!(env, log10pRefByAllele, "keySet", "()Ljava/util/Set;", &[])?.l()?;
        let keys = env.auto_local(keys);
        if !invoke!(
            env,
            allelesUsedInGenotyping,
            "containsAll",
            "(Ljava/util/Collection;)Z",
            &[(&*keys).into()]
        )?
        .z()?
        {
            let m = display(env, log10pRefByAllele)?;
            let a = display(env, allelesUsedInGenotyping)?;
            return invalid(env,format!("log10pRefByAllele doesn't contain all of the alleles used in genotyping: log10pRefByAllele {m} but allelesUsedInGenotyping {a}"));
        }
        let alleleCountsOfMLE = counts.to_vec();
        let a = env.new_object(
            "java/util/ArrayList",
            "(Ljava/util/Collection;)V",
            &[allelesUsedInGenotyping.into()],
        )?;
        let a = env.auto_local(a);
        let list = env
            .call_static_method(
                "java/util/Collections",
                "unmodifiableList",
                "(Ljava/util/List;)Ljava/util/List;",
                &[(&*a).into()],
            )?
            .l()?;
        let allelesUsedInGenotyping = env.auto_local(list);
        let map = env.new_object(
            "java/util/LinkedHashMap",
            "(Ljava/util/Map;)V",
            &[log10pRefByAllele.into()],
        )?;
        let map = env.auto_local(map);
        let immutable = env
            .call_static_method(
                "java/util/Collections",
                "unmodifiableMap",
                "(Ljava/util/Map;)Ljava/util/Map;",
                &[(&*map).into()],
            )?
            .l()?;
        Ok(Self {
            alleleCountsOfMLE,
            allelesUsedInGenotyping,
            log10PosteriorOfNoVariant,
            log10pRefByAllele: env.auto_local(immutable),
        })
    }
    pub fn getAlleleCountsOfMLE(&self) -> Vec<i32> {
        self.alleleCountsOfMLE.clone()
    }
    pub fn getAlleleCountAtMLE(&self, env: &mut JNIEnv, allele: &JObject) -> Result<i32> {
        crate::annotation_values::require_variant(env, allele)?;
        if !invoke!(env, allele, "isNonReference", "()Z", &[])?.z()? {
            let text = display(env, allele)?;
            env.throw_new(
                "java/lang/IllegalStateException",
                format!("Cannot get the alt allele index for reference allele {text}"),
            )?;
            return Err(Error::JavaException);
        }
        let idx = invoke!(
            env,
            &self.allelesUsedInGenotyping,
            "indexOf",
            "(Ljava/lang/Object;)I",
            &[allele.into()]
        )?
        .i()?;
        if idx < 0 {
            let text = display(env, allele)?;
            let list = display(env, &self.allelesUsedInGenotyping)?;
            return invalid(env, format!("could not find allele {text} in {list}"));
        }
        let i = idx - 1;
        if let Some(v) = self.alleleCountsOfMLE.get(i as usize) {
            return Ok(*v);
        }
        env.throw_new(
            "java/lang/ArrayIndexOutOfBoundsException",
            format!(
                "Index {i} out of bounds for length {}",
                self.alleleCountsOfMLE.len()
            ),
        )?;
        Err(Error::JavaException)
    }
    pub fn getAllelesUsedInGenotyping(&self) -> &JObject<'j> {
        &self.allelesUsedInGenotyping
    }
    pub fn log10ProbOnlyRefAlleleExists(&self) -> f64 {
        self.log10PosteriorOfNoVariant
    }
    pub fn log10ProbVariantPresent(&self, env: &mut JNIEnv) -> Result<f64> {
        math_utils::log10OneMinusPow10(env, self.log10PosteriorOfNoVariant)
    }
    pub fn passesThreshold(
        &self,
        env: &mut JNIEnv,
        allele: &JObject,
        phredScaleQualThreshold: f64,
    ) -> Result<bool> {
        crate::annotation_values::require_variant(env, allele)?;
        Ok(self.getLog10PosteriorOfAlleleAbsent(env, allele)? + EPSILON
            < quality_utils::qualToErrorProbLog10(env, phredScaleQualThreshold)?)
    }
    pub fn getLog10PosteriorOfAlleleAbsent(
        &self,
        env: &mut JNIEnv,
        allele: &JObject,
    ) -> Result<f64> {
        crate::annotation_values::require_variant(env, allele)?;
        let value = invoke!(
            env,
            &self.log10pRefByAllele,
            "get",
            "(Ljava/lang/Object;)Ljava/lang/Object;",
            &[allele.into()]
        )?
        .l()?;
        let value = env.auto_local(value);
        if value.is_null() {
            let text = display(env, allele)?;
            return invalid(env, format!("Unknown allele {text}"));
        }
        invoke!(env, &value, "doubleValue", "()D", &[])?.d()
    }
    pub fn toString<'a>(&self, env: &mut JNIEnv<'a>) -> Result<JObject<'a>> {
        let byAllele = env.new_object("java/util/LinkedList", "()V", &[])?;
        let it = invoke!(
            env,
            &self.allelesUsedInGenotyping,
            "iterator",
            "()Ljava/util/Iterator;",
            &[]
        )?
        .l()?;
        while invoke!(env, &it, "hasNext", "()Z", &[])?.z()? {
            env.with_local_frame(16, |env| -> Result<()> {
                let a = invoke!(env, &it, "next", "()Ljava/lang/Object;", &[])?.l()?;
                if invoke!(env, &a, "isNonReference", "()Z", &[])?.z()? {
                    let count = self.getAlleleCountAtMLE(env, &a)?;
                    let n = env
                        .call_static_method(
                            "java/lang/Integer",
                            "valueOf",
                            "(I)Ljava/lang/Integer;",
                            &[count.into()],
                        )?
                        .l()?;
                    let posterior = self.getLog10PosteriorOfAlleleAbsent(env, &a)?;
                    let p = boxed(env, posterior)?;
                    let line = format(env, "%s => MLE %d / posterior %.2f", &[&a, &n, &p])?;
                    invoke!(
                        env,
                        &byAllele,
                        "add",
                        "(Ljava/lang/Object;)Z",
                        &[(&line).into()]
                    )?;
                }
                Ok(())
            })?;
        }
        let probability = self.log10ProbVariantPresent(env)?;
        let p = boxed(env, probability)?;
        let sep = env.new_string("\n\t\t")?;
        let joined = env
            .call_static_method(
                "java/lang/String",
                "join",
                "(Ljava/lang/CharSequence;Ljava/lang/Iterable;)Ljava/lang/String;",
                &[(&sep).into(), (&byAllele).into()],
            )?
            .l()?;
        format(
            env,
            "AFCalc%n\t\tlog10PosteriorOfVariant=%.2f%n\t\t%s",
            &[&p, &joined],
        )
    }
}
