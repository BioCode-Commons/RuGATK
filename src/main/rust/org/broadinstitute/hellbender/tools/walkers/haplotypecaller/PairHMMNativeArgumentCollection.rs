//! Native PairHMM settings forwarded to the original GATK nativebindings.
#![allow(non_snake_case)]

#[cfg(feature = "htsjdk-jni")]
use crate::reference_types::HtsResult;
#[cfg(feature = "htsjdk-jni")]
use jni::{
    objects::{JObject, JValue},
    JNIEnv,
};

#[derive(Clone, Copy, Debug)]
pub struct PairHMMNativeArgumentCollection {
    pub pairHmmNativeThreads: i32,
    pub useDoublePrecision: bool,
}

impl Default for PairHMMNativeArgumentCollection {
    fn default() -> Self {
        Self {
            pairHmmNativeThreads: 4,
            useDoublePrecision: false,
        }
    }
}

#[cfg(feature = "htsjdk-jni")]
impl PairHMMNativeArgumentCollection {
    /// Allocate a fresh argument object for each call. Native code owns the
    /// interpretation of the thread count, including non-positive values.
    pub fn getPairHMMArgs<'j>(&self, env: &mut JNIEnv<'j>) -> HtsResult<JObject<'j>> {
        let args = env.new_object(
            "org/broadinstitute/gatk/nativebindings/pairhmm/PairHMMNativeArguments",
            "()V",
            &[],
        )?;
        let args = env.auto_local(args);
        env.set_field(
            &args,
            "maxNumberOfThreads",
            "I",
            self.pairHmmNativeThreads.into(),
        )?;
        env.set_field(
            &args,
            "useDoublePrecision",
            "Z",
            JValue::Bool(self.useDoublePrecision.into()),
        )?;
        Ok(args.forget())
    }
}
