//! Native PD settings are independent of the ordinary PairHMM settings.
#![allow(non_snake_case, non_camel_case_types)]
#[derive(Clone, Copy, Debug, PartialEq, Eq)]
pub enum AVXLevel {
    FASTEST_AVAILABLE,
    SCALAR,
    AVX2,
    AVX512,
}
#[derive(Clone, Copy, Debug, PartialEq, Eq)]
pub enum OpenMPSetting {
    FASTEST_AVAILABLE,
    ENABLE,
    DISABLE,
}
pub const THREADS: i32 = 8;
pub const AVX_LEVEL: AVXLevel = AVXLevel::FASTEST_AVAILABLE;
pub const MEMLIMIT: i32 = 1024;
pub const OPEN_MP_SETTING: OpenMPSetting = OpenMPSetting::FASTEST_AVAILABLE;

#[derive(Clone, Copy, Debug)]
pub struct PDPairHMMNativeArgumentCollection {
    pub pairHmmNativeThreads: i32,
    pub avxLevel: AVXLevel,
    pub memoryLimit: i32,
    pub openMP: OpenMPSetting,
}
impl Default for PDPairHMMNativeArgumentCollection {
    fn default() -> Self {
        Self {
            pairHmmNativeThreads: THREADS,
            avxLevel: AVX_LEVEL,
            memoryLimit: MEMLIMIT,
            openMP: OPEN_MP_SETTING,
        }
    }
}

#[cfg(feature = "htsjdk-jni")]
use crate::{
    java_stack_trace::{AtJavaSite, Site},
    reference_types::HtsResult,
};
#[cfg(feature = "htsjdk-jni")]
use jni::{objects::JObject, JNIEnv};

#[cfg(feature = "htsjdk-jni")]
const CLASS: &str = "org/broadinstitute/gatk/nativebindings/pdhmm/PDHMMNativeArguments";
#[cfg(feature = "htsjdk-jni")]
const AVX_CLASS: &str =
    "org/broadinstitute/gatk/nativebindings/pdhmm/PDHMMNativeArguments$AVXLevel";
#[cfg(feature = "htsjdk-jni")]
const AVX_SIG: &str =
    "Lorg/broadinstitute/gatk/nativebindings/pdhmm/PDHMMNativeArguments$AVXLevel;";
#[cfg(feature = "htsjdk-jni")]
const OPEN_MP_CLASS: &str =
    "org/broadinstitute/gatk/nativebindings/pdhmm/PDHMMNativeArguments$OpenMPSetting";
#[cfg(feature = "htsjdk-jni")]
const OPEN_MP_SIG: &str =
    "Lorg/broadinstitute/gatk/nativebindings/pdhmm/PDHMMNativeArguments$OpenMPSetting;";

#[cfg(feature = "htsjdk-jni")]
impl PDPairHMMNativeArgumentCollection {
    pub fn getPDPairHMMArgs<'j>(&self, env: &mut JNIEnv<'j>) -> HtsResult<JObject<'j>> {
        self.nativeArguments(env, "getPDPairHMMArgs", 34)
    }

    pub fn getDefaultPDPairHMMArgs<'j>(env: &mut JNIEnv<'j>) -> HtsResult<JObject<'j>> {
        Self::default().nativeArguments(env, "getDefaultPDPairHMMArgs", 43)
    }

    /// The nativebindings setter owns memory validation. In particular it
    /// runs after assigning threads and AVX and before assigning OpenMP.
    fn nativeArguments<'j>(
        &self,
        env: &mut JNIEnv<'j>,
        method: &'static str,
        firstLine: i32,
    ) -> HtsResult<JObject<'j>> {
        let site = |offset| {
            Site::new(
            "org.broadinstitute.hellbender.tools.walkers.haplotypecaller.PDPairHMMNativeArgumentCollection",
            method, "PDPairHMMNativeArgumentCollection.java", firstLine + offset,
        )
        };
        env.with_local_frame_returning_local(16, |env| {
            let args = env.new_object(CLASS, "()V", &[]).at_pending(env, site(0))?;
            env.set_field(
                &args,
                "maxNumberOfThreads",
                "I",
                self.pairHmmNativeThreads.into(),
            )
            .at_pending(env, site(1))?;
            let avx = match self.avxLevel {
                AVXLevel::FASTEST_AVAILABLE => "FASTEST_AVAILABLE",
                AVXLevel::SCALAR => "SCALAR",
                AVXLevel::AVX2 => "AVX2",
                AVXLevel::AVX512 => "AVX512",
            };
            let level = env
                .get_static_field(AVX_CLASS, avx, AVX_SIG)
                .at_pending(env, site(2))?
                .l()?;
            env.set_field(&args, "avxLevel", AVX_SIG, (&level).into())
                .at_pending(env, site(2))?;
            env.call_method(
                &args,
                "setMaxMemoryInMB",
                "(I)V",
                &[self.memoryLimit.into()],
            )
            .at_pending(env, site(3))?;
            let openMP = match self.openMP {
                OpenMPSetting::FASTEST_AVAILABLE => "FASTEST_AVAILABLE",
                OpenMPSetting::ENABLE => "ENABLE",
                OpenMPSetting::DISABLE => "DISABLE",
            };
            let setting = env
                .get_static_field(OPEN_MP_CLASS, openMP, OPEN_MP_SIG)
                .at_pending(env, site(4))?
                .l()?;
            env.set_field(&args, "openMPSetting", OPEN_MP_SIG, (&setting).into())
                .at_pending(env, site(4))?;
            Ok(args)
        })
    }
}
