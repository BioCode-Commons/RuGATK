//! Population genotype posteriors and reference-block posterior extraction.
#![allow(non_snake_case)]
use crate::{
    instance_method::invoke,
    reference_types::{Failure, HtsResult},
};
use jni::{
    objects::{JIntArray, JObject, JObjectArray},
    JNIEnv,
};

fn parse(env: &mut JNIEnv, s: &JObject) -> HtsResult<i32> {
    if !s.is_null() && !env.is_instance_of(s, "java/lang/String")? {
        return Err(Failure(
            3,
            "java.lang.ClassCastException: Expected a String posterior".into(),
        ));
    }
    Ok(env
        .call_static_method(
            "java/lang/Integer",
            "parseInt",
            "(Ljava/lang/String;)I",
            &[s.into()],
        )?
        .i()?)
}
fn unbox(env: &mut JNIEnv, value: &JObject) -> HtsResult<i32> {
    if value.is_null() {
        return Err(Failure(3,"java.lang.NullPointerException: Cannot invoke \"java.lang.Integer.intValue()\" because the return value of \"java.util.List.get(int)\" is null".into()));
    }
    if !env.is_instance_of(value, "java/lang/Integer")? {
        return Err(Failure(
            3,
            "java.lang.ClassCastException: Expected an Integer posterior".into(),
        ));
    }
    Ok(invoke!(env, value, "intValue", "()I", &[])?.i()?)
}
pub fn extractInts(env: &mut JNIEnv, value: &JObject) -> HtsResult<Vec<i32>> {
    if !value.is_null() && env.is_instance_of(value, "java/util/List")? {
        let first = invoke!(env, value, "get", "(I)Ljava/lang/Object;", &[0.into()])?.l()?;
        let strings = !first.is_null() && env.is_instance_of(&first, "java/lang/String")?;
        let n = invoke!(env, value, "size", "()I", &[])?.i()?;
        let mut values = Vec::with_capacity(n as usize);
        if strings {
            let it = invoke!(env, value, "iterator", "()Ljava/util/Iterator;", &[])?.l()?;
            while invoke!(env, &it, "hasNext", "()Z", &[])?.z()? {
                let item = invoke!(env, &it, "next", "()Ljava/lang/Object;", &[])?.l()?;
                let item = env.auto_local(item);
                values.push(parse(env, &item)?);
            }
        } else {
            let item = invoke!(env, value, "get", "(I)Ljava/lang/Object;", &[0.into()])?.l()?;
            if item.is_null() {
                return Err(Failure(3,"java.lang.NullPointerException: Cannot invoke \"Object.getClass()\" because the return value of \"java.util.List.get(int)\" is null".into()));
            }
            if !env.is_instance_of(&item, "java/lang/Integer")? {
                let class = env.get_object_class(item)?;
                let name = crate::reference_types::text(env, &class, "getCanonicalName")?;
                return Err(Failure(3,format!("java.lang.IllegalStateException: BUG: The AC values should be an Integer, but was {name}")));
            }
            for i in 0..n {
                let item = invoke!(env, value, "get", "(I)Ljava/lang/Object;", &[i.into()])?.l()?;
                let item = env.auto_local(item);
                values.push(unbox(env, &item)?);
            }
        }
        Ok(values)
    } else if !value.is_null() && env.is_instance_of(value, "java/lang/Integer")? {
        Ok(vec![unbox(env, value)?])
    } else if !value.is_null() && env.is_instance_of(value, "java/lang/String")? {
        Ok(vec![parse(env, value)?])
    } else {
        Err(Failure(
            3,
            "java.lang.IllegalArgumentException: VCF does not have properly formatted MLEAC or AC."
                .into(),
        ))
    }
}

pub fn parsePosteriorsIntoPhredSpace<'j>(
    env: &mut JNIEnv<'j>,
    g: &JObject,
) -> HtsResult<JIntArray<'j>> {
    let key = env.new_string(crate::gatk_vcf_constants::PHRED_SCALED_POSTERIORS_KEY)?;
    let pp = invoke!(
        env,
        g,
        "getExtendedAttribute",
        "(Ljava/lang/String;)Ljava/lang/Object;",
        &[(&key).into()]
    )?
    .l()?;
    let string = !pp.is_null() && env.is_instance_of(&pp, "java/lang/String")?;
    if pp.is_null()
        || (string && invoke!(env, &pp, "charAt", "(I)C", &[0.into()])?.c()? == u16::from(b'.'))
    {
        return Ok(invoke!(env, g, "getPL", "()[I", &[])?.l()?.into());
    }
    let values = if string {
        let comma = env.new_string(",")?;
        let parts = JObjectArray::from(
            invoke!(
                env,
                &pp,
                "split",
                "(Ljava/lang/String;)[Ljava/lang/String;",
                &[(&comma).into()]
            )?
            .l()?,
        );
        let n = env.get_array_length(&parts)?;
        let mut values = Vec::with_capacity(n as usize);
        for i in 0..n {
            let field = env.get_object_array_element(&parts, i)?;
            let field = env.auto_local(field);
            values.push(parse(env, &field)?);
        }
        values
    } else {
        extractInts(env, &pp)?
    };
    let arr = env.new_int_array(values.len() as i32)?;
    env.set_int_array_region(&arr, 0, &values)?;
    Ok(arr)
}

use crate::{
    gatk_variant_context_utils::{germline::determineReferenceAllele, use_pls},
    gatk_vcf_constants::{GENOTYPE_PRIOR_KEY, MLE_ALLELE_COUNT_KEY, PHRED_SCALED_POSTERIORS_KEY},
    homo_sapiens_constants::DEFAULT_PLOIDY,
    java_stack_trace::Site,
    math_utils::{
        dirichletMultinomial, maxElementIndex, maxElementIndexInt, normalizeLog10, sum, sum_ints,
    },
    reference_confidence_variant_context_merger::remapAlleles,
};
use jni::objects::JDoubleArray;

const MIN_SAMPLES_TO_USE_INPUTS: i32 = 10;
const GL: &str = "htsjdk/variant/variantcontext/GenotypeLikelihoods";
const ALLELE: &str = "htsjdk/variant/variantcontext/Allele";
const GC: &str = "htsjdk/variant/variantcontext/GenotypesContext";

/// Model settings supplied by the caller. HC and CalculateGenotypePosteriors
/// have distinct choices for missing resources and population counts.
#[derive(Clone, Copy, Debug)]
pub struct PosteriorProbabilitiesOptions {
    pub snpPriorDirichlet: f64,
    pub indelPriorDirichlet: f64,
    pub useInputSamplesAlleleCounts: bool,
    pub useMLEAC: bool,
    pub ignoreInputSamplesForMissingResources: bool,
    pub useFlatPriorsForIndels: bool,
}

fn site(method: &'static str, line: i32) -> Site {
    Site::new(
        "org.broadinstitute.hellbender.tools.walkers.variantutils.PosteriorProbabilitiesUtils",
        method,
        "PosteriorProbabilitiesUtils.java",
        line,
    )
}

fn boxed<'j>(env: &mut JNIEnv<'j>, i: i32) -> HtsResult<JObject<'j>> {
    Ok(env
        .call_static_method(
            "java/lang/Integer",
            "valueOf",
            "(I)Ljava/lang/Integer;",
            &[i.into()],
        )?
        .l()?)
}

fn formatPair(env: &mut JNIEnv, template: &str, a: &JObject, b: &JObject) -> HtsResult<String> {
    let args = env.new_object_array(2, "java/lang/Object", JObject::null())?;
    env.set_object_array_element(&args, 0, a)?;
    env.set_object_array_element(&args, 1, b)?;
    let template = env.new_string(template)?;
    let text = jni::objects::JString::from(
        env.call_static_method(
            "java/lang/String",
            "format",
            "(Ljava/lang/String;[Ljava/lang/Object;)Ljava/lang/String;",
            &[(&template).into(), (&args).into()],
        )?
        .l()?,
    );
    let result = env.get_string(&text)?.into();
    Ok(result)
}

fn hasRealLikelihoods(env: &mut JNIEnv, g: &JObject) -> HtsResult<bool> {
    if !invoke!(env, g, "hasLikelihoods", "()Z", &[])?.z()? {
        return Ok(false);
    }
    if invoke!(env, g, "hasDP", "()Z", &[])?.z()? && invoke!(env, g, "getDP", "()I", &[])?.i()? == 0
    {
        let pl = JIntArray::from(invoke!(env, g, "getPL", "()[I", &[])?.l()?);
        let mut values = vec![0; env.get_array_length(&pl)? as usize];
        env.get_int_array_region(&pl, 0, &mut values)?;
        let index = maxElementIndexInt(&values);
        return Ok(*values.get(index).ok_or_else(|| {
            Failure(
                3,
                "java.lang.ArrayIndexOutOfBoundsException: Index 0 out of bounds for length 0"
                    .into(),
            )
        })? > 0);
    }
    Ok(true)
}

fn getLikelihoodsVector(env: &mut JNIEnv, g: &JObject) -> HtsResult<Option<Vec<f64>>> {
    if !hasRealLikelihoods(env, g)? {
        return Ok(None);
    }
    let gl = invoke!(
        env,
        g,
        "getLikelihoods",
        "()Lhtsjdk/variant/variantcontext/GenotypeLikelihoods;",
        &[]
    )?
    .l()?;
    let raw = JDoubleArray::from(invoke!(env, &gl, "getAsVector", "()[D", &[])?.l()?);
    let mut result = vec![0.0; env.get_array_length(&raw)? as usize];
    env.get_double_array_region(&raw, 0, &mut result)?;
    Ok(Some(result))
}

pub fn parsePosteriorsIntoProbSpace(env: &mut JNIEnv, g: &JObject) -> HtsResult<Option<Vec<f64>>> {
    env.with_local_frame(16, |env| {
        let key = env.new_string(PHRED_SCALED_POSTERIORS_KEY)?;
        let pp = invoke!(
            env,
            g,
            "getExtendedAttribute",
            "(Ljava/lang/String;)Ljava/lang/Object;",
            &[(&key).into()]
        )?
        .l()?;
        if pp.is_null() {
            return getLikelihoodsVector(env, g);
        }
        if env.is_instance_of(&pp, "java/lang/String")? {
            if invoke!(env, &pp, "charAt", "(I)C", &[0.into()])?.c()? == u16::from(b'.') {
                return getLikelihoodsVector(env, g);
            }
            let comma = env.new_string(",")?;
            let fields = JObjectArray::from(
                invoke!(
                    env,
                    &pp,
                    "split",
                    "(Ljava/lang/String;)[Ljava/lang/String;",
                    &[(&comma).into()]
                )?
                .l()?,
            );
            let n = env.get_array_length(&fields)?;
            let mut out = Vec::with_capacity(n as usize);
            for i in 0..n {
                let field = env.get_object_array_element(&fields, i)?;
                let field = env.auto_local(field);
                out.push(
                    env.call_static_method(
                        "java/lang/Double",
                        "parseDouble",
                        "(Ljava/lang/String;)D",
                        &[(&*field).into()],
                    )?
                    .d()?
                        / -10.0,
                );
            }
            Ok(Some(out))
        } else {
            Ok(Some(
                extractInts(env, &pp)?
                    .into_iter()
                    .map(|i| f64::from(i) / -10.0)
                    .collect(),
            ))
        }
    })
}

fn genotypeCount(n: usize) -> i32 {
    let n = n as i32;
    n.wrapping_mul(n.wrapping_add(1)) / 2
}

pub fn getDirichletPrior(
    env: &mut JNIEnv,
    knownCountsByAllele: &[f64],
    ploidy: i32,
    useFlatPrior: bool,
) -> HtsResult<Vec<f64>> {
    if ploidy != 2 {
        return Err(site("getDirichletPrior", 282).native(Failure(
            3,
            "java.lang.IllegalStateException: Genotype priors not yet implemented for ploidy != 2"
                .into(),
        )));
    }
    let _sumOfKnownCounts = sum(knownCountsByAllele);
    let n = knownCountsByAllele.len();
    let length = genotypeCount(n);
    if length < 0 {
        return Err(Failure(
            3,
            format!("java.lang.NegativeArraySizeException: {length}"),
        ));
    }
    let mut priors = vec![0.0; length as usize];
    let mut index = 0;
    for allele2 in 0..n {
        for allele1 in 0..=allele2 {
            let slot=priors.get_mut(index).ok_or_else(||Failure(3,format!("java.lang.ArrayIndexOutOfBoundsException: Index {index} out of bounds for length {length}")))?;
            *slot = if useFlatPrior {
                1.0
            } else {
                let mut counts = vec![0; n];
                counts[allele1] += 1;
                counts[allele2] += 1;
                dirichletMultinomial(env, knownCountsByAllele, &counts)?
            };
            index += 1;
        }
    }
    Ok(priors)
}

/// The List<double[]> overload. Null vectors remain null even under a prior.
pub fn calculatePosteriorProbsForGenotypes(
    env: &mut JNIEnv,
    genotypeLikelihoods: &[Option<Vec<f64>>],
    knownAlleleCountsByAllele: &[f64],
    ploidy: i32,
    useFlatPriors: bool,
) -> HtsResult<Vec<Option<Vec<f64>>>> {
    if ploidy != 2 {
        return Err(site("calculatePosteriorProbs",229).native(Failure(3,"java.lang.IllegalStateException: Genotype posteriors not yet implemented for ploidy != 2".into())));
    }
    let priors = getDirichletPrior(env, knownAlleleCountsByAllele, ploidy, useFlatPriors)?;
    let mut posteriors = Vec::with_capacity(genotypeLikelihoods.len());
    for row in genotypeLikelihoods {
        let Some(values) = row else {
            posteriors.push(None);
            continue;
        };
        if values.len() != priors.len() {
            let expected = boxed(env, genotypeCount(knownAlleleCountsByAllele.len()))?;
            let actual = boxed(env, values.len() as i32)?;
            let message = formatPair(
                env,
                "Likelihoods not of correct size: expected %d, observed %d",
                &expected,
                &actual,
            )?;
            return Err(site("calculatePosteriorProbs", 239).native(Failure(
                3,
                format!("java.lang.IllegalStateException: {message}"),
            )));
        }
        let mut post: Vec<_> = values.iter().zip(&priors).map(|(&v, &p)| v + p).collect();
        normalizeLog10(env, &mut post)?;
        posteriors.push(Some(post));
    }
    Ok(posteriors)
}

/// The single-vector overload.
pub fn calculatePosteriorProbsForGenotype(
    env: &mut JNIEnv,
    genotypeLikelihoods: Option<Vec<f64>>,
    knownAlleleCountsByAllele: &[f64],
    ploidy: i32,
    useFlatPriors: bool,
) -> HtsResult<Option<Vec<f64>>> {
    let mut results = calculatePosteriorProbsForGenotypes(
        env,
        &[genotypeLikelihoods],
        knownAlleleCountsByAllele,
        ploidy,
        useFlatPriors,
    )
    .map_err(|e| site("calculatePosteriorProbs", 264).propagates(env, e))?;
    Ok(results.pop().flatten())
}

fn size(env: &mut JNIEnv, list: &JObject) -> HtsResult<i32> {
    Ok(invoke!(env, list, "size", "()I", &[])?.i()?)
}
fn get<'j>(env: &mut JNIEnv<'j>, list: &JObject, i: i32) -> HtsResult<JObject<'j>> {
    Ok(invoke!(env, list, "get", "(I)Ljava/lang/Object;", &[i.into()])?.l()?)
}
fn alleles<'j>(env: &mut JNIEnv<'j>, vc: &JObject) -> HtsResult<JObject<'j>> {
    Ok(invoke!(env, vc, "getAlleles", "()Ljava/util/List;", &[])?.l()?)
}
fn alternates<'j>(env: &mut JNIEnv<'j>, vc: &JObject) -> HtsResult<JObject<'j>> {
    Ok(invoke!(env, vc, "getAlternateAlleles", "()Ljava/util/List;", &[])?.l()?)
}
fn nonRef<'j>(env: &mut JNIEnv<'j>) -> HtsResult<JObject<'j>> {
    Ok(env
        .get_static_field(
            ALLELE,
            "NON_REF_ALLELE",
            "Lhtsjdk/variant/variantcontext/Allele;",
        )?
        .l()?)
}
fn maxPloidy(env: &mut JNIEnv, vc: &JObject) -> HtsResult<i32> {
    Ok(invoke!(env, vc, "getMaxPloidy", "(I)I", &[DEFAULT_PLOIDY.into()])?.i()?)
}
fn genotype<'j>(env: &mut JNIEnv<'j>, vc: &JObject, i: i32) -> HtsResult<JObject<'j>> {
    Ok(invoke!(
        env,
        vc,
        "getGenotype",
        "(I)Lhtsjdk/variant/variantcontext/Genotype;",
        &[i.into()]
    )?
    .l()?)
}

fn getAlleleCounts(env: &mut JNIEnv, key: &JObject, context: &JObject) -> HtsResult<Vec<i32>> {
    let value = invoke!(
        env,
        context,
        "getAttribute",
        "(Ljava/lang/String;)Ljava/lang/Object;",
        &[key.into()]
    )?
    .l()?;
    let check = if value.is_null() {
        None
    } else if env.is_instance_of(&value, "java/util/List")? {
        Some((size(env, &value)?, 365))
    } else if env.is_instance_of(&value, "java/lang/String")?
        || env.is_instance_of(&value, "java/lang/Integer")?
    {
        Some((1, 370))
    } else {
        None
    };
    if let Some((length, line)) = check {
        let alt = alternates(env, context)?;
        if length != size(env, &alt)? {
            let contig = invoke!(env, context, "getContig", "()Ljava/lang/String;", &[])?.l()?;
            let start = invoke!(env, context, "getStart", "()I", &[])?.i()?;
            let position = boxed(env, start)?;
            let message=formatPair(env,"Variant does not contain the same number of MLE allele counts as alternate alleles for record at %s:%d",&contig,&position)?;
            return Err(Failure(2, message).with_java_trace(
                "org.broadinstitute.hellbender.exceptions.UserException",
                &[site("getAlleleCounts", line)],
            ));
        }
    }
    extractInts(env, &value)
}
fn readCount(env: &mut JNIEnv, counts: &JObject, allele: &JObject) -> HtsResult<i32> {
    let raw = invoke!(
        env,
        counts,
        "get",
        "(Ljava/lang/Object;)Ljava/lang/Object;",
        &[allele.into()]
    )?
    .l()?;
    unbox(env, &raw)
}
fn countOrZero(env: &mut JNIEnv, counts: &JObject, allele: &JObject) -> HtsResult<i32> {
    let zero = boxed(env, 0)?;
    let raw = invoke!(
        env,
        counts,
        "getOrDefault",
        "(Ljava/lang/Object;Ljava/lang/Object;)Ljava/lang/Object;",
        &[allele.into(), (&zero).into()]
    )?
    .l()?;
    unbox(env, &raw)
}
fn putCount(env: &mut JNIEnv, counts: &JObject, allele: &JObject, value: i32) -> HtsResult<()> {
    let number = boxed(env, value)?;
    invoke!(
        env,
        counts,
        "put",
        "(Ljava/lang/Object;Ljava/lang/Object;)Ljava/lang/Object;",
        &[allele.into(), (&number).into()]
    )?;
    Ok(())
}
fn has(env: &mut JNIEnv, context: &JObject, key: &JObject) -> HtsResult<bool> {
    Ok(invoke!(
        env,
        context,
        "hasAttribute",
        "(Ljava/lang/String;)Z",
        &[key.into()]
    )?
    .z()?)
}

fn addAlleleCounts(
    env: &mut JNIEnv,
    counts: &JObject,
    context: &JObject,
    remapped: &JObject,
    useAC: bool,
) -> HtsResult<()> {
    let mle = env.new_string(MLE_ALLELE_COUNT_KEY)?;
    let ac = if has(env, context, &mle)? && !useAC {
        getAlleleCounts(env, &mle, context)?
    } else {
        let key = env.new_string("AC")?;
        if has(env, context, &key)? {
            getAlleleCounts(env, &key, context)?
        } else {
            let alt = alternates(env, context)?;
            let mut values = Vec::with_capacity(size(env, &alt)? as usize);
            let alt = alternates(env, context)?;
            let it = invoke!(env, &alt, "iterator", "()Ljava/util/Iterator;", &[])?.l()?;
            while invoke!(env, &it, "hasNext", "()Z", &[])?.z()? {
                let item = invoke!(env, &it, "next", "()Ljava/lang/Object;", &[])?.l()?;
                let item = env.auto_local(item);
                values.push(
                    invoke!(
                        env,
                        context,
                        "getCalledChrCount",
                        "(Lhtsjdk/variant/variantcontext/Allele;)I",
                        &[(&*item).into()]
                    )?
                    .i()?,
                );
            }
            values
        }
    };
    let mut i = 0;
    loop {
        let all = alleles(env, context)?;
        let all = env.auto_local(all);
        if i >= size(env, &all)? {
            break;
        }
        env.with_local_frame(20,|env|->HtsResult<()> {
            let a=get(env,remapped,i)?;
            let all=alleles(env,context)?;
            let orig=get(env,&all,i)?;
            let count=if invoke!(env,&a,"isReference","()Z",&[])?.z()? {
                let an=env.new_string("AN")?;
                let number=if has(env,context,&an)? {
                    invoke!(env,context,"getAttributeAsInt","(Ljava/lang/String;I)I",&[(&an).into(),(-1).into()])?.i()?
                } else {invoke!(env,context,"getCalledChrCount","()I",&[])?.i()?};
                let value=number.wrapping_sub(sum_ints(&ac) as i32);
                env.call_static_method("java/lang/Math","max","(II)I",&[value.into(),0.into()])?.i()?
            } else {
                let alt=alternates(env,context)?;
                let index=invoke!(env,&alt,"indexOf","(Ljava/lang/Object;)I",&[(&orig).into()])?.i()?;
                *ac.get(index as usize).ok_or_else(||Failure(3,format!("java.lang.ArrayIndexOutOfBoundsException: Index {index} out of bounds for length {}",ac.len())))?
            };
            if !invoke!(env,counts,"containsKey","(Ljava/lang/Object;)Z",&[(&a).into()])?.z()? {
                putCount(env,counts,&a,0)?;
            }
            let current=readCount(env,counts,&a)?;
            putCount(env,counts,&a,count.wrapping_add(current))
        })?;
        i += 1;
    }
    Ok(())
}

fn maximum(env: &mut JNIEnv, opts: &PosteriorProbabilitiesOptions) -> HtsResult<f64> {
    Ok(env
        .call_static_method(
            "java/lang/Math",
            "max",
            "(DD)D",
            &[
                opts.snpPriorDirichlet.into(),
                opts.indelPriorDirichlet.into(),
            ],
        )?
        .d()?)
}
fn doubles<'j>(env: &mut JNIEnv<'j>, values: &[f64]) -> HtsResult<JDoubleArray<'j>> {
    let array = env.new_double_array(values.len() as i32)?;
    env.set_double_array_region(&array, 0, values)?;
    Ok(array)
}

fn knownAlleleCounts(
    env: &mut JNIEnv,
    vc: &JObject,
    resources: &JObject,
    missing: i32,
    opts: &PosteriorProbabilitiesOptions,
    counts: &JObject,
    discovered: bool,
) -> HtsResult<Vec<f64>> {
    let singleton = env.new_object_array(1, "htsjdk/variant/variantcontext/VariantContext", vc)?;
    let input = env
        .call_static_method(
            "java/util/Arrays",
            "asList",
            "([Ljava/lang/Object;)Ljava/util/List;",
            &[(&singleton).into()],
        )?
        .l()?;
    let union = env
        .call_static_method(
            "org/apache/commons/collections/ListUtils",
            "union",
            "(Ljava/util/List;Ljava/util/List;)Ljava/util/List;",
            &[resources.into(), (&input).into()],
        )?
        .l()?;
    let contig = crate::reference_types::text(env, vc, "getContig")?;
    let start = invoke!(env, vc, "getStart", "()I", &[])?.i()?;
    let end = invoke!(env, vc, "getEnd", "()I", &[])?.i()?;
    let loc = crate::simple_interval::SimpleInterval::new(Some(&contig), start, end)
        .map_err(|e| Failure(3, e.to_string()))?;
    let common = determineReferenceAllele(env, &union, |env, item| {
        Ok(loc.getStart() == invoke!(env, item, "getStart", "()I", &[])?.i()?)
    })?;
    let orig = remapAlleles(env, vc, &common)?;
    let extra = if invoke!(env, resources, "isEmpty", "()Z", &[])?.z()? {
        DEFAULT_PLOIDY.wrapping_mul(missing)
    } else {
        0
    };
    let it = invoke!(env, resources, "iterator", "()Ljava/util/Iterator;", &[])?.l()?;
    while invoke!(env, &it, "hasNext", "()Z", &[])?.z()? {
        env.with_local_frame(32, |env| -> HtsResult<()> {
            let r = invoke!(env, &it, "next", "()Ljava/lang/Object;", &[])?.l()?;
            if invoke!(env, &r, "getStart", "()I", &[])?.i()?
                == invoke!(env, vc, "getStart", "()I", &[])?.i()?
            {
                let remapped = remapAlleles(env, &r, &common)?;
                addAlleleCounts(env, counts, &r, &remapped, !opts.useMLEAC)?;
            }
            Ok(())
        })?;
    }
    if (opts.useInputSamplesAlleleCounts && !invoke!(env, resources, "isEmpty", "()Z", &[])?.z()?)
        || (invoke!(env, resources, "isEmpty", "()Z", &[])?.z()? && discovered)
    {
        addAlleleCounts(env, counts, vc, &orig, !opts.useMLEAC)?;
    }
    let old = countOrZero(env, counts, &common)?;
    putCount(env, counts, &common, old.wrapping_add(extra))?;
    let keys = invoke!(env, counts, "keySet", "()Ljava/util/Set;", &[])?.l()?;
    let other = env.new_object(
        "java/util/HashSet",
        "(Ljava/util/Collection;)V",
        &[(&keys).into()],
    )?;
    invoke!(
        env,
        &other,
        "removeAll",
        "(Ljava/util/Collection;)Z",
        &[(&orig).into()]
    )?;
    let mut values = vec![0.0; size(env, &orig)? as usize];
    for (i, x) in values.iter_mut().enumerate() {
        *x = env.with_local_frame(10, |env| -> HtsResult<f64> {
            let allele = get(env, &orig, i as i32)?;
            let prior = if invoke!(env, &allele, "length", "()I", &[])?.i()?
                == invoke!(env, &common, "length", "()I", &[])?.i()?
            {
                opts.snpPriorDirichlet
            } else if invoke!(env, &allele, "isSymbolic", "()Z", &[])?.z()? {
                maximum(env, opts)?
            } else {
                opts.indelPriorDirichlet
            };
            Ok(prior + f64::from(countOrZero(env, counts, &allele)?))
        })?;
    }
    let non_ref = nonRef(env)?;
    let index = invoke!(
        env,
        vc,
        "getAlleleIndex",
        "(Lhtsjdk/variant/variantcontext/Allele;)I",
        &[(&non_ref).into()]
    )?
    .i()?;
    if index != -1 {
        let prior = maximum(env, opts)?;
        let it = invoke!(env, &other, "iterator", "()Ljava/util/Iterator;", &[])?.l()?;
        let mut resource_only = Vec::new();
        while invoke!(env, &it, "hasNext", "()Z", &[])?.z()? {
            resource_only.push(env.with_local_frame(6, |env| -> HtsResult<f64> {
                let a = invoke!(env, &it, "next", "()Ljava/lang/Object;", &[])?.l()?;
                Ok(f64::from(readCount(env, counts, &a)?))
            })?);
        }
        let raw = doubles(env, &resource_only)?;
        let stream = env
            .call_static_method(
                "java/util/Arrays",
                "stream",
                "([D)Ljava/util/stream/DoubleStream;",
                &[(&raw).into()],
            )?
            .l()?;
        let total = invoke!(env, &stream, "sum", "()D", &[])?.d()?;
        let n = values.len();
        *values.get_mut(index as usize).ok_or_else(||Failure(3,format!("java.lang.ArrayIndexOutOfBoundsException: Index {index} out of bounds for length {n}")))?=prior+total;
    }
    Ok(values)
}

fn phredList<'j>(env: &mut JNIEnv<'j>, values: &JDoubleArray) -> HtsResult<JObject<'j>> {
    let gl = env
        .call_static_method(
            GL,
            "fromLog10Likelihoods",
            "([D)Lhtsjdk/variant/variantcontext/GenotypeLikelihoods;",
            &[values.into()],
        )?
        .l()?;
    let pl = invoke!(env, &gl, "getAsPLs", "()[I", &[])?.l()?;
    Ok(env
        .call_static_method(
            "org/broadinstitute/hellbender/relocated/com/google/common/primitives/Ints",
            "asList",
            "([I)Ljava/util/List;",
            &[(&pl).into()],
        )?
        .l()?)
}

fn setPosterior(
    env: &mut JNIEnv,
    vc: &JObject,
    index: i32,
    gb: &JObject,
    values: &[f64],
) -> HtsResult<()> {
    let ploidy = maxPloidy(env, vc)?;
    let posterior = doubles(env, values)?;
    let targets = alleles(env, vc)?;
    let original = genotype(env, vc, index)?;
    use_pls::makeGenotypeCall(env, ploidy, gb, values, &posterior, &targets, &original)?;
    let key = env.new_string(PHRED_SCALED_POSTERIORS_KEY)?;
    let pp = phredList(env, &posterior)?;
    invoke!(
        env,
        gb,
        "attribute",
        "(Ljava/lang/String;Ljava/lang/Object;)Lhtsjdk/variant/variantcontext/GenotypeBuilder;",
        &[(&key).into(), (&pp).into()]
    )?;
    let shallow = invoke!(
        env,
        gb,
        "makeWithShallowCopy",
        "()Lhtsjdk/variant/variantcontext/Genotype;",
        &[]
    )?
    .l()?;
    if !invoke!(env, &shallow, "hasPL", "()Z", &[])?.z()? {
        let best = maxElementIndex(values)? as i32;
        let gq = env
            .call_static_method(
                GL,
                "getGQLog10FromLikelihoods",
                "(I[D)D",
                &[best.into(), (&posterior).into()],
            )?
            .d()?;
        invoke!(
            env,
            gb,
            "log10PError",
            "(D)Lhtsjdk/variant/variantcontext/GenotypeBuilder;",
            &[gq.into()]
        )?;
        let original = genotype(env, vc, index)?;
        let p = invoke!(env, &original, "getPloidy", "()I", &[])?.i()?;
        let counts = crate::genotypes_cache::get(p, best).map_err(|m| Failure(3, m.into()))?;
        let choices = alleles(env, vc)?;
        let calls =
            crate::allele_subsetting_utils::subset::asAlleleList(env, &counts, &choices, p)?;
        invoke!(
            env,
            gb,
            "alleles",
            "(Ljava/util/List;)Lhtsjdk/variant/variantcontext/GenotypeBuilder;",
            &[(&calls).into()]
        )?;
    }
    Ok(())
}

/// Apply population genotype priors to an HTSJDK VariantContext. The resources
/// argument is the upstream List<VariantContext>, including overlapping records.
pub fn calculatePosteriorProbs<'j>(
    env: &mut JNIEnv<'j>,
    vc1: &JObject,
    resources: &JObject,
    numRefSamplesFromMissingResources: i32,
    opts: &PosteriorProbabilitiesOptions,
) -> HtsResult<JObject<'j>> {
    if vc1.is_null() {
        return Err(Failure(
            3,
            "java.lang.IllegalArgumentException: VariantContext vc1 is null".into(),
        ));
    }
    env.with_local_frame_returning_local(64,|env|{
        let counts=env.new_object("java/util/HashMap","()V",&[])?;
        let discovered=!opts.ignoreInputSamplesForMissingResources && (invoke!(env,vc1,"getNSamples","()I",&[])?.i()? >= MIN_SAMPLES_TO_USE_INPUTS || numRefSamplesFromMissingResources!=0);
        let known=env.with_local_frame(48,|env|knownAlleleCounts(env,vc1,resources,numRefSamplesFromMissingResources,opts,&counts,discovered))?;
        let gs=invoke!(env,vc1,"getGenotypes","()Lhtsjdk/variant/variantcontext/GenotypesContext;",&[])?.l()?;
        let it=invoke!(env,&gs,"iterator","()Ljava/util/Iterator;",&[])?.l()?;
        let mut likelihoods=Vec::new();
        while invoke!(env,&it,"hasNext","()Z",&[])?.z()? {
            let g=invoke!(env,&it,"next","()Ljava/lang/Object;",&[])?.l()?;
            let g=env.auto_local(g);
            likelihoods.push(parsePosteriorsIntoProbSpace(env,&g)?);
        }
        let flat=(!invoke!(env,vc1,"isSNP","()Z",&[])?.z()? && opts.useFlatPriorsForIndels)
            || (invoke!(env,resources,"isEmpty","()Z",&[])?.z()? && !discovered && numRefSamplesFromMissingResources==0);
        let ploidy=maxPloidy(env,vc1)?;
        let posteriors=calculatePosteriorProbsForGenotypes(env,&likelihoods,&known,ploidy,flat)
            .map_err(|e|site("calculatePosteriorProbs",130).propagates(env,e))?;
        let newContext=env.call_static_method(GC,"create","()Lhtsjdk/variant/variantcontext/GenotypesContext;",&[])?.l()?;
        let mut i=0;
        while i<invoke!(env,vc1,"getNSamples","()I",&[])?.i()? {
            env.with_local_frame(48,|env| -> HtsResult<()> {
                let original=genotype(env,vc1,i)?;
                let builder=env.new_object("htsjdk/variant/variantcontext/GenotypeBuilder","(Lhtsjdk/variant/variantcontext/Genotype;)V",&[(&original).into()])?;
                let g=genotype(env,vc1,i)?;
                let phase=invoke!(env,&g,"isPhased","()Z",&[])?.z()?;
                invoke!(env,&builder,"phased","(Z)Lhtsjdk/variant/variantcontext/GenotypeBuilder;",&[phase.into()])?;
                if let Some(post)=posteriors.get(i as usize).ok_or_else(||Failure(3,format!("java.lang.IndexOutOfBoundsException: Index {i} out of bounds for length {}",posteriors.len())))? {
                    setPosterior(env,vc1,i,&builder,post)?;
                }
                let call=invoke!(env,&builder,"make","()Lhtsjdk/variant/variantcontext/Genotype;",&[])?.l()?;
                invoke!(env,&newContext,"add","(Lhtsjdk/variant/variantcontext/Genotype;)Z",&[(&call).into()])?;
                Ok(())
            })?;
            i+=1;
        }
        // Upstream recomputes the prior for the PG annotation after calling genotypes.
        let p=maxPloidy(env,vc1)?;
        let priors=getDirichletPrior(env,&known,p,flat)?;
        let raw=doubles(env,&priors)?;
        let phred=phredList(env,&raw)?;
        let copy=env.new_object("htsjdk/variant/variantcontext/VariantContextBuilder","(Lhtsjdk/variant/variantcontext/VariantContext;)V",&[vc1.into()])?;
        let builder=invoke!(env,&copy,"genotypes","(Lhtsjdk/variant/variantcontext/GenotypesContext;)Lhtsjdk/variant/variantcontext/VariantContextBuilder;",&[(&newContext).into()])?.l()?;
        let alt=alternates(env,vc1)?;
        let block=size(env,&alt)?==1 && {
            let a=alleles(env,vc1)?;
            let n=nonRef(env)?;
            invoke!(env,&a,"contains","(Ljava/lang/Object;)Z",&[(&n).into()])?.z()?
        };
        if !block {
            let pg=env.new_string(GENOTYPE_PRIOR_KEY)?;
            let b=invoke!(env,&builder,"attribute","(Ljava/lang/String;Ljava/lang/Object;)Lhtsjdk/variant/variantcontext/VariantContextBuilder;",&[(&pg).into(),(&phred).into()])?.l()?;
            env.call_static_method("htsjdk/variant/variantcontext/VariantContextUtils","calculateChromosomeCounts","(Lhtsjdk/variant/variantcontext/VariantContextBuilder;Z)V",&[(&b).into(),true.into()])?;
        }
        Ok(invoke!(env,&builder,"make","()Lhtsjdk/variant/variantcontext/VariantContext;",&[])?.l()?)
    })
}
