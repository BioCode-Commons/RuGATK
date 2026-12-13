//! Shared runtime settings from GATK Utils.
use crate::reference_types::HtsResult;
use jni::JNIEnv;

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
