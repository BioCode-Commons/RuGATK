//! Commons Math and JDK operations shared by the standalone worker and an active HTSJDK JVM.
use jni::{
    errors::Result,
    objects::{JObject, JValue},
    JNIEnv,
};
const COMMONS: &str = "org/apache/commons/math3/util/CombinatoricsUtils";

pub(crate) fn coefficient(env: &mut JNIEnv, n: i32, k: i32) -> Result<i64> {
    env.call_static_method(
        COMMONS,
        "binomialCoefficient",
        "(II)J",
        &[n.into(), k.into()],
    )?
    .j()
}

pub(crate) fn diagnostic(
    env: &mut JNIEnv,
    n: i32,
    k: i32,
    ploidy: i32,
    allele_count: i32,
) -> Result<String> {
    let value = env
        .call_static_method(
            COMMONS,
            "binomialCoefficientDouble",
            "(II)D",
            &[n.into(), k.into()],
        )?
        .d()?;
    let boxed = env
        .call_static_method(
            "java/lang/Double",
            "valueOf",
            "(D)Ljava/lang/Double;",
            &[value.into()],
        )?
        .l()?;
    let arguments = env.new_object_array(3, "java/lang/Object", JObject::null())?;
    env.set_object_array_element(&arguments, 2, boxed)?;
    for (index, number) in [ploidy, allele_count].into_iter().enumerate() {
        let number = env
            .call_static_method(
                "java/lang/Integer",
                "valueOf",
                "(I)Ljava/lang/Integer;",
                &[number.into()],
            )?
            .l()?;
        env.set_object_array_element(&arguments, index as i32, number)?;
    }
    let format = env.new_string(
        "the number of genotypes is too large for ploidy %d and %d alleles: approx. %.0f",
    )?;
    let result = env
        .call_static_method(
            "java/lang/String",
            "format",
            "(Ljava/lang/String;[Ljava/lang/Object;)Ljava/lang/String;",
            &[JValue::Object(&format), JValue::Object(&arguments)],
        )?
        .l()?;

    let text: String = env.get_string(&result.into())?.into();
    Ok(text)
}
