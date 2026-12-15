//! Selection and lifetime of the PairHMM used by ordinary HaplotypeCaller.
#![allow(non_snake_case, non_camel_case_types)]
#[path = "VectorLoglessPairHMM.rs"]
mod vector;
use crate::{
    pairhmm::{jdk_math::JdkMath, Log10Math, Log10Mode},
    reference_types::{Failure, HtsResult},
};
use jni::{objects::{GlobalRef, JObject}, JNIEnv, JavaVM};
use vector::VectorLoglessPairHMM;

pub const BASE_QUALITY_SCORE_THRESHOLD: i8 = 18;
pub const DEPENDENCIES: &str = concat!(
    include_str!("../../../../../bridge/reference-release.sha256"),
    include_str!("../../../../../bridge/read-release.sha256"),
    include_str!("../../../../../bridge/header-release.sha256"),
    include_str!("../../../../../bridge/pairhmm-release.sha256")
);
pub fn verified_classpath(directory: &std::path::Path) -> Result<String, String> {
    crate::reference_jvm::pinned_jvm::verified_classpath(directory, DEPENDENCIES)
}

#[derive(Debug, Clone, Copy, PartialEq, Eq)]
pub enum Implementation {
    EXACT,
    ORIGINAL,
    LOGLESS_CACHING,
    AVX_LOGLESS_CACHING,
    AVX_LOGLESS_CACHING_OMP,
    FASTEST_AVAILABLE,
}
pub enum PairHMM<'vm> {
    Log10(Log10Mode, Log10Math<'vm>),
    Vector(VectorLoglessPairHMM),
    Logless(crate::pairhmm::logless::LoglessPairHMM<'vm>),
}
impl Implementation {
    pub fn makeNewHMM<'vm>(
        self,
        env: &mut JNIEnv,
        vm: &'vm JavaVM,
        maxNumberOfThreads: i32,
        useDoublePrecision: bool,
    ) -> HtsResult<PairHMM<'vm>> {
        let args = crate::pairhmm_native_argument_collection::PairHMMNativeArgumentCollection {
            pairHmmNativeThreads: maxNumberOfThreads,
            useDoublePrecision,
        }.getPairHMMArgs(env)?;
        let args = env.auto_local(args);
        self.makeNewHMMWithArgs(env, vm, &args)
    }

    pub(crate) fn makeNewHMMWithArgs<'vm>(
        self,
        env: &mut JNIEnv,
        vm: &'vm JavaVM,
        args: &JObject,
    ) -> HtsResult<PairHMM<'vm>> {
        use Implementation::*;
        let mut load = |omp| VectorLoglessPairHMM::load(env, omp, args);
        match self {
            EXACT | ORIGINAL => Ok(PairHMM::Log10(
                if self == EXACT {
                    Log10Mode::Exact
                } else {
                    Log10Mode::Original
                },
                Log10Math::new(JdkMath::new(vm)?),
            )),
            AVX_LOGLESS_CACHING | AVX_LOGLESS_CACHING_OMP => {
                let omp = self == AVX_LOGLESS_CACHING_OMP;
                load(omp)?.map(PairHMM::Vector).ok_or_else(|| {
                    Failure(
                        2,
                        if omp {
                            "Machine does not support OpenMP AVX PairHMM."
                        } else {
                            "Machine does not support AVX PairHMM."
                        }
                        .into(),
                    )
                })
            }
            FASTEST_AVAILABLE => {
                for omp in [true, false] {
                    if let Some(engine) = load(omp)? {
                        return Ok(PairHMM::Vector(engine));
                    }
                }
                LOGLESS_CACHING.makeNewHMMWithArgs(env, vm, args)
            }
            LOGLESS_CACHING => Ok(PairHMM::Logless(
                crate::pairhmm::logless::LoglessPairHMM::new(Log10Math::new(JdkMath::new(vm)?))?,
            )),
        }
    }
}
impl PairHMM<'_> {
    pub fn implementation(&self) -> Implementation {
        use Implementation::*;
        match self {
            Self::Logless(_) => LOGLESS_CACHING,
            Self::Vector(v) if v.omp => AVX_LOGLESS_CACHING_OMP,
            Self::Vector(_) => AVX_LOGLESS_CACHING,
            Self::Log10(Log10Mode::Exact, _) => EXACT,
            Self::Log10(Log10Mode::Original, _) => ORIGINAL,
        }
    }
    pub fn close(self, env: &mut JNIEnv) -> HtsResult<()> {
        match self {
            Self::Vector(engine) => engine.close(env),
            Self::Log10(..) | Self::Logless(_) => Ok(()),
        }
    }
}

/// Optional per-read, per-haplotype output shared by scalar and GKL PairHMM.
pub(crate) struct ResultsWriter(GlobalRef);

impl ResultsWriter {
    pub(crate) fn setAndInitializeDebugOutputStream(env: &mut JNIEnv, path: &str) -> HtsResult<Self> {
        env.with_local_frame(16, |env| {
            let stream = crate::gatk_path::getOutputStream(env, path)?;
            let writer = env.new_object("java/io/OutputStreamWriter", "(Ljava/io/OutputStream;)V", &[(&stream).into()])?;
            let header = env.new_string("# hap-bases read-bases read-qual read-ins-qual read-del-qual gcp expected-result")?;
            let result = env.call_method(&writer, "write", "(Ljava/lang/String;)V", &[(&header).into()]);
            Self::io(env, result.map(|_| ()), "setAndInitializeDebugOutputStream", 369)?;
            Ok(Self(env.new_global_ref(writer)?))
        })
    }

    /// fields are the exact read bases, base qualities, insertion GOP,
    /// deletion GOP and gap continuation bytes used in scoring, in that order.
    pub(crate) fn writeToResultsFileIfApplicable(
        &self,
        env: &mut JNIEnv,
        allele: &JObject,
        fields: &[JObject],
        lk: f64,
    ) -> HtsResult<()> {
        let args = env.new_object_array(7, "java/lang/Object", JObject::null())?;
        for (i, bases) in [allele, &fields[0]].into_iter().enumerate() {
            let text = env.new_object("java/lang/String", "([B)V", &[bases.into()])?;
            env.set_object_array_element(&args, i as i32, text)?;
        }
        for (i, q) in fields[1..].iter().enumerate() {
            let text = env.call_static_method("htsjdk/samtools/SAMUtils", "phredToFastq", "([B)Ljava/lang/String;", &[q.into()])?.l()?;
            env.set_object_array_element(&args, i as i32 + 2, text)?;
        }
        let boxed = env.call_static_method("java/lang/Double", "valueOf", "(D)Ljava/lang/Double;", &[lk.into()])?.l()?;
        env.set_object_array_element(&args, 6, boxed)?;
        let pattern = env.new_string("\n%s %s %s %s %s %s %e")?;
        let text = env.call_static_method("java/lang/String", "format", "(Ljava/lang/String;[Ljava/lang/Object;)Ljava/lang/String;", &[(&pattern).into(), (&args).into()])?.l()?;
        let result = env.call_method(self.0.as_obj(), "write", "(Ljava/lang/String;)V", &[(&text).into()]);
        Self::io(env, result.map(|_| ()), "writeToResultsFileIfApplicable", 382)
    }

    pub(crate) fn close(self, env: &mut JNIEnv) -> HtsResult<()> {
        let result = env.call_method(self.0.as_obj(), "close", "()V", &[]);
        Self::io(env, result.map(|_| ()), "close", 399)
    }

    fn io(env: &mut JNIEnv, result: jni::errors::Result<()>, method: &'static str, line: i32) -> HtsResult<()> {
        if let Err(error) = result {
            if let Some(cause) = crate::reference_types::exception_if(env, "java/io/IOException")? {
                let msg = if method == "close" {
                    "Error closing the pairHMM debug output stream"
                } else {
                    "Error writing to specified HMM results output stream"
                };
                let site = crate::java_stack_trace::Site::new("org.broadinstitute.hellbender.utils.pairhmm.PairHMM", method, "PairHMM.java", line);
                return Err(crate::gatk_exception::GATKException::new(msg.into()).raise(env, &cause, site)?);
            }
            return Err(error.into());
        }
        Ok(())
    }
}
