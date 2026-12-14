//! Site-level counts and genotype quality summaries using the original Commons Math and JDK.
#![allow(non_snake_case)]
use crate::annotation_values::{
    array_list, empty_map, for_each_genotype, put, require_variant, string_key,
};
use crate::gatk_vcf_constants::{GQ_MEAN_KEY, GQ_STDEV_KEY, NOCALL_CHROM_KEY};
use jni::{
    errors::Result,
    objects::JObject,
    signature::{Primitive, ReturnType},
    JNIEnv,
};

pub fn getKeyNames<'a>(env: &mut JNIEnv<'a>) -> Result<JObject<'a>> {
    let array = env.new_object_array(3, "java/lang/String", JObject::null())?;
    for (i, key) in [NOCALL_CHROM_KEY, GQ_MEAN_KEY, GQ_STDEV_KEY]
        .iter()
        .enumerate()
    {
        let key = string_key(env, key)?;
        env.set_object_array_element(&array, i as i32, key)?;
    }
    array_list(env, &array)
}

fn formatted_stat<'a>(env: &mut JNIEnv<'a>, stats: &JObject, method: &str) -> Result<JObject<'a>> {
    let value = env.call_method(stats, method, "()D", &[])?.d()?;
    let boxed = env
        .call_static_method(
            "java/lang/Double",
            "valueOf",
            "(D)Ljava/lang/Double;",
            &[value.into()],
        )?
        .l()?;
    let args = env.new_object_array(1, "java/lang/Object", boxed)?;
    let pattern = env.new_string("%.2f")?;
    env.call_static_method(
        "java/lang/String",
        "format",
        "(Ljava/lang/String;[Ljava/lang/Object;)Ljava/lang/String;",
        &[(&pattern).into(), (&args).into()],
    )?
    .l()
}

pub fn annotate<'a>(env: &mut JNIEnv<'a>, variant: &JObject) -> Result<JObject<'a>> {
    require_variant(env, variant)?;
    if !env.call_method(variant, "hasGenotypes", "()Z", &[])?.z()? {
        return empty_map(env);
    }
    let map = env.new_object("java/util/LinkedHashMap", "()V", &[])?;
    let no_calls = env
        .call_method(variant, "getNoCallCount", "()I", &[])?
        .i()?;
    let boxed = env
        .call_static_method(
            "java/lang/Integer",
            "valueOf",
            "(I)Ljava/lang/Integer;",
            &[no_calls.into()],
        )?
        .l()?;
    put(env, &map, NOCALL_CHROM_KEY, &boxed)?;
    let mut qualities = Vec::new();
    let genotypes = env
        .call_method(
            variant,
            "getGenotypes",
            "()Lhtsjdk/variant/variantcontext/GenotypesContext;",
            &[],
        )?
        .l()?;
    let class = env.find_class("htsjdk/variant/variantcontext/Genotype")?;
    let has_gq = env.get_method_id(&class, "hasGQ", "()Z")?;
    let get_gq = env.get_method_id(&class, "getGQ", "()I")?;
    for_each_genotype(env, &genotypes, &class, |env, genotype| {
        // The iterator checked the receiver class. Each return and argument
        // type below matches the method signature resolved above.
        unsafe {
            if env
                .call_method_unchecked(
                    genotype,
                    has_gq,
                    ReturnType::Primitive(Primitive::Boolean),
                    &[],
                )?
                .z()?
            {
                let quality = env
                    .call_method_unchecked(
                        genotype,
                        get_gq,
                        ReturnType::Primitive(Primitive::Int),
                        &[],
                    )?
                    .i()?;
                qualities.push(f64::from(quality));
            }
        }
        Ok(())
    })?;
    if qualities.is_empty() {
        return Ok(map);
    }
    let stats_class = "org/apache/commons/math3/stat/descriptive/DescriptiveStatistics";
    let stats = if let [quality] = qualities.as_slice() {
        // In the release's Commons Math 3.5, ResizableDoubleArray(double[])
        // copies its input only when length > 1. Use GATK's addValue for one.
        let stats = env.new_object(stats_class, "()V", &[])?;
        env.call_method(&stats, "addValue", "(D)V", &[(*quality).into()])?;
        stats
    } else {
        let values = env.new_double_array(qualities.len() as i32)?;
        env.set_double_array_region(&values, 0, &qualities)?;
        env.new_object(stats_class, "([D)V", &[(&values).into()])?
    };
    let mean = formatted_stat(env, &stats, "getMean")?;
    put(env, &map, GQ_MEAN_KEY, &mean)?;
    if qualities.len() > 1 {
        let sd = formatted_stat(env, &stats, "getStandardDeviation")?;
        put(env, &map, GQ_STDEV_KEY, &sd)?;
    }
    Ok(map)
}
