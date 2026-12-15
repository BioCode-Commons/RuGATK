//! Selection and lifetime of the PairHMM used by ordinary HaplotypeCaller.
#![allow(non_snake_case, non_camel_case_types)]
#[path = "VectorLoglessPairHMM.rs"]
mod vector;
use crate::{
    pairhmm::{jdk_math::JdkMath, Log10Math, Log10Mode},
    reference_types::{Failure, HtsResult},
};
use jni::{JNIEnv, JavaVM};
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
        use Implementation::*;
        let mut load =
            |omp| VectorLoglessPairHMM::load(env, omp, maxNumberOfThreads, useDoublePrecision);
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
                LOGLESS_CACHING.makeNewHMM(env, vm, maxNumberOfThreads, useDoublePrecision)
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
