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
