//! Shared runtime settings from GATK Utils.
#[cfg(feature = "htsjdk-jni")]
use crate::reference_types::HtsResult;
#[cfg(feature = "htsjdk-jni")]
use jni::JNIEnv;

#[cfg(feature = "htsjdk-jni")]
#[allow(non_snake_case)]
pub(crate) fn forceJVMLocaleToUSEnglish(env: &mut JNIEnv) -> HtsResult<()> {
    let us = env
        .get_static_field("java/util/Locale", "US", "Ljava/util/Locale;")?
        .l()?;
    env.call_static_method(
        "java/util/Locale",
        "setDefault",
        "(Ljava/util/Locale;)V",
        &[(&us).into()],
    )?;
    Ok(())
}

#[allow(non_snake_case)]
pub(crate) fn validIndex(index: i32, length: i32) -> crate::sample_list::SampleResult<i32> {
    use crate::sample_list::illegal;
    if index < 0 {
        return Err(illegal(format!("the index cannot be negative: {index}")));
    }
    if index >= length {
        return Err(illegal(format!(
            "the index points past the last element of the collection or array: {index} > {}",
            length.wrapping_sub(1)
        )));
    }
    Ok(index)
}

/// Utils.nonNull(Object) checks the incoming JNI reference before invoking its methods.
#[cfg(feature = "htsjdk-jni")]
#[allow(non_snake_case)]
pub(crate) fn nonNull(object: &jni::objects::JObject) -> HtsResult<()> {
    if object.is_null() {
        Err(crate::reference_types::Failure(
            3,
            "java.lang.IllegalArgumentException: Null object is not allowed here.".into(),
        ))
    } else {
        Ok(())
    }
}

#[cfg(feature = "htsjdk-jni")]
#[allow(non_snake_case)]
pub(crate) fn getDateTimeForDisplay(
    env: &mut JNIEnv,
    time: &jni::objects::JObject,
) -> HtsResult<String> {
    let style = env
        .get_static_field(
            "java/time/format/FormatStyle",
            "LONG",
            "Ljava/time/format/FormatStyle;",
        )?
        .l()?;
    let fmt = env
        .call_static_method(
            "java/time/format/DateTimeFormatter",
            "ofLocalizedDateTime",
            "(Ljava/time/format/FormatStyle;)Ljava/time/format/DateTimeFormatter;",
            &[(&style).into()],
        )?
        .l()?;
    let date = env
        .call_method(
            time,
            "format",
            "(Ljava/time/format/DateTimeFormatter;)Ljava/lang/String;",
            &[(&fmt).into()],
        )?
        .l()?;
    crate::reference_types::text(env, &date, "toString")
}

#[cfg(feature = "native-genotypes")]
const GATK_RANDOM_SEED: i64 = 47_382_911;

/// Explicitly seeded stream for callers that own their random state.
#[cfg(feature = "native-genotypes")]
#[allow(non_snake_case)]
pub fn newRandomGenerator() -> rupicard_jdk::java::util::random::Random {
    rupicard_jdk::java::util::random::Random::new(GATK_RANDOM_SEED)
}

/// Both ordinary QD and AS_QD draw from the same java.util.Random. Preserve
/// the cached second Gaussian across commands in a long-lived process.
#[cfg(feature = "native-genotypes")]
pub trait GaussianSource {
    #[allow(non_snake_case)]
    fn nextGaussian(&mut self) -> f64;
}

#[cfg(feature = "native-genotypes")]
impl GaussianSource for rupicard_jdk::java::util::random::Random {
    fn nextGaussian(&mut self) -> f64 {
        rupicard_jdk::java::util::random::Random::nextGaussian(self)
    }
}

#[cfg(all(feature = "jvm-free", not(feature = "htsjdk-jni")))]
pub(crate) struct SharedRandom;

#[cfg(all(feature = "jvm-free", not(feature = "htsjdk-jni")))]
#[allow(non_snake_case)]
pub(crate) fn getRandomGenerator() -> SharedRandom {
    SharedRandom
}

#[cfg(all(feature = "jvm-free", not(feature = "htsjdk-jni")))]
impl GaussianSource for SharedRandom {
    fn nextGaussian(&mut self) -> f64 {
        use std::sync::{Mutex, OnceLock};
        // Random.nextGaussian is synchronized in Java. Acquire only for
        // that call, never while decoding, calculating or writing a site.
        static RANDOM: OnceLock<Mutex<rupicard_jdk::java::util::random::Random>> = OnceLock::new();
        RANDOM
            .get_or_init(|| Mutex::new(newRandomGenerator()))
            .lock()
            .unwrap_or_else(|e| e.into_inner())
            .nextGaussian()
    }
}

/// Utils owns the generator for the lifetime of the running JVM. Do not
/// recreate it when constructing an engine, traversing another interval
/// or changing between allele-specific and ordinary annotations.
#[cfg(feature = "htsjdk-jni")]
#[allow(non_snake_case)]
pub fn getRandomGenerator(env: &mut JNIEnv) -> HtsResult<&'static jni::objects::JObject<'static>> {
    use std::sync::OnceLock;
    static RANDOM: OnceLock<jni::objects::GlobalRef> = OnceLock::new();
    if RANDOM.get().is_none() {
        let random = env.new_object("java/util/Random", "(J)V", &[GATK_RANDOM_SEED.into()])?;
        let random = env.auto_local(random);
        let _ = RANDOM.set(env.new_global_ref(&*random)?);
    }
    Ok(RANDOM.get().expect("random generator initialized").as_obj())
}

#[cfg(feature = "htsjdk-jni")]
#[allow(non_snake_case)]
pub fn getRandomDataGenerator(
    env: &mut JNIEnv,
) -> HtsResult<&'static jni::objects::JObject<'static>> {
    use std::sync::OnceLock;
    static RANDOM_DATA: OnceLock<jni::objects::GlobalRef> = OnceLock::new();
    if RANDOM_DATA.get().is_none() {
        let well = env.new_object(
            "org/apache/commons/math3/random/Well19937c",
            "(J)V",
            &[GATK_RANDOM_SEED.into()],
        )?;
        let well = env.auto_local(well);
        let data = env.new_object(
            "org/apache/commons/math3/random/RandomDataGenerator",
            "(Lorg/apache/commons/math3/random/RandomGenerator;)V",
            &[(&*well).into()],
        )?;
        let data = env.auto_local(data);
        let _ = RANDOM_DATA.set(env.new_global_ref(&*data)?);
    }
    Ok(RANDOM_DATA
        .get()
        .expect("random data generator initialized")
        .as_obj())
}

#[cfg(feature = "htsjdk-jni")]
#[allow(non_snake_case)]
pub fn resetRandomGenerator(env: &mut JNIEnv) -> HtsResult<()> {
    let random = getRandomGenerator(env)?;
    env.call_method(random, "setSeed", "(J)V", &[GATK_RANDOM_SEED.into()])?;
    let data = getRandomDataGenerator(env)?;
    env.call_method(data, "reSeed", "(J)V", &[GATK_RANDOM_SEED.into()])?;
    Ok(())
}

/// A second generator, independent of the JDK stream used for reservoir sampling.
#[cfg(feature = "jvm-free")]
#[allow(non_snake_case)]
pub(crate) fn newRandomDataGenerator() -> commons_math::random::Well19937c {
    commons_math::random::Well19937c::from_i64(GATK_RANDOM_SEED)
}
