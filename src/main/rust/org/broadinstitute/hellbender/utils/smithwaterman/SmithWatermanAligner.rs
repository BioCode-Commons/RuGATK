//! GATK's SmithWatermanAligner factory. The native arm uses the release Intel GKL binding.
#![allow(non_snake_case, non_camel_case_types)]
#[path = "SmithWatermanIntelAligner.rs"]
mod intel;
#[path = "SWNativeAlignerWrapper.rs"]
mod native_wrapper;
use crate::smith_waterman::{self, OverhangStrategy, Parameters};
pub use intel::SmithWatermanIntelAligner;
use jni::{
    errors::Error,
    objects::{JObject, JString},
    JNIEnv,
};
pub use native_wrapper::SWNativeAlignerWrapper;
use std::sync::atomic::{AtomicI64, Ordering};

/// Classpath additions used by the official HTSJDK, Log4j and GKL objects at this boundary.
pub const DEPENDENCIES: &str = concat!(
    include_str!("../../../../../bridge/reference-release.sha256"),
    include_str!("../../../../../bridge/read-release.sha256"),
    include_str!("../../../../../bridge/header-release.sha256"),
    include_str!("../../../../../bridge/smithwaterman-release.sha256")
);

/// Verify the pinned original release classes before constructing a dedicated host JVM.
pub fn verified_classpath(directory: &std::path::Path) -> Result<String, String> {
    crate::reference_jvm::pinned_jvm::verified_classpath(directory, DEPENDENCIES)
}

#[derive(Debug)]
pub enum AlignmentError {
    HardwareFeatureException,
    Java(Error),
}
impl std::fmt::Display for AlignmentError {
    fn fmt(&self, f: &mut std::fmt::Formatter<'_>) -> std::fmt::Result {
        match self {
            Self::HardwareFeatureException => {
                f.write_str("Machine does not support AVX SmithWaterman.")
            }
            Self::Java(e) => e.fmt(f),
        }
    }
}
impl std::error::Error for AlignmentError {}
impl From<Error> for AlignmentError {
    fn from(e: Error) -> Self {
        Self::Java(e)
    }
}
pub type AlignmentResult<T> = Result<T, AlignmentError>;
pub struct SmithWatermanAlignment<'j> {
    pub cigar: JObject<'j>,
    pub alignment_offset: i32,
}
impl SmithWatermanAlignment<'_> {
    pub fn getCigar(&self) -> &JObject<'_> {
        &self.cigar
    }
    pub fn getAlignmentOffset(&self) -> i32 {
        self.alignment_offset
    }
}
#[derive(Clone, Copy, Debug, Eq, PartialEq)]
pub enum Implementation {
    FASTEST_AVAILABLE,
    AVX_ENABLED,
    JAVA,
}
pub enum SmithWatermanAligner {
    Java,
    Intel(SmithWatermanIntelAligner),
}
// The upstream Java scalar singleton shares a cumulative, unsynchronized long counter.
static JAVA_TIME: AtomicI64 = AtomicI64::new(0);

pub(super) fn nano_time(env: &mut JNIEnv) -> jni::errors::Result<i64> {
    env.call_static_method("java/lang/System", "nanoTime", "()J", &[])?
        .j()
}
pub(super) fn log_info(env: &mut JNIEnv, message: &JObject) -> jni::errors::Result<()> {
    let logger = crate::logging_utils::getLogger(
        env,
        "org.broadinstitute.hellbender.utils.smithwaterman.SmithWatermanAligner",
    )?;
    env.call_method(logger, "info", "(Ljava/lang/String;)V", &[message.into()])?;
    Ok(())
}
pub(super) fn close_log(env: &mut JNIEnv, pattern: &str, nanos: i64) -> jni::errors::Result<()> {
    let message = format_close(env, pattern, nanos)?;
    log_info(env, &message)
}

#[doc(hidden)]
pub fn format_close<'j>(
    env: &mut JNIEnv<'j>,
    pattern: &str,
    nanos: i64,
) -> jni::errors::Result<JObject<'j>> {
    let boxed = env
        .call_static_method(
            "java/lang/Double",
            "valueOf",
            "(D)Ljava/lang/Double;",
            &[(nanos as f64 * 1e-9).into()],
        )?
        .l()?;
    let args = env.new_object_array(1, "java/lang/Object", &boxed)?;
    let format = env.new_string(pattern)?;
    let message = env
        .call_static_method(
            "java/lang/String",
            "format",
            "(Ljava/lang/String;[Ljava/lang/Object;)Ljava/lang/String;",
            &[(&format).into(), (&args).into()],
        )?
        .l()?;
    Ok(message)
}
pub(super) fn throw_java<T>(env: &mut JNIEnv, class: &str, msg: &str) -> AlignmentResult<T> {
    env.throw_new(class, msg)?;
    Err(AlignmentError::Java(Error::JavaException))
}
pub(super) fn cigar<'j>(
    env: &mut JNIEnv<'j>,
    text: &JObject,
    offset: i32,
) -> AlignmentResult<SmithWatermanAlignment<'j>> {
    let cigar = env
        .call_static_method(
            "htsjdk/samtools/TextCigarCodec",
            "decode",
            "(Ljava/lang/String;)Lhtsjdk/samtools/Cigar;",
            &[text.into()],
        )?
        .l()?;
    Ok(SmithWatermanAlignment {
        cigar,
        alignment_offset: offset,
    })
}
pub(super) const PARAM: &str = "org/broadinstitute/gatk/nativebindings/smithwaterman/SWParameters";
pub(super) const STRATEGY: &str =
    "org/broadinstitute/gatk/nativebindings/smithwaterman/SWOverhangStrategy";
pub(super) const STRATEGY_SIG: &str =
    "Lorg/broadinstitute/gatk/nativebindings/smithwaterman/SWOverhangStrategy;";
fn parameters<'j>(env: &mut JNIEnv<'j>, p: Parameters) -> jni::errors::Result<JObject<'j>> {
    env.new_object(
        PARAM,
        "(IIII)V",
        &[
            p.match_value.into(),
            p.mismatch_penalty.into(),
            p.gap_open_penalty.into(),
            p.gap_extend_penalty.into(),
        ],
    )
}
fn jstrategy<'j>(env: &mut JNIEnv<'j>, s: OverhangStrategy) -> jni::errors::Result<JObject<'j>> {
    let name = match s {
        OverhangStrategy::SoftClip => "SOFTCLIP",
        OverhangStrategy::Ignore => "IGNORE",
        OverhangStrategy::Indel => "INDEL",
        OverhangStrategy::LeadingIndel => "LEADING_INDEL",
    };
    env.get_static_field(STRATEGY, name, STRATEGY_SIG)?.l()
}
impl SmithWatermanAligner {
    #[doc(hidden)]
    pub fn logAccelerated(env: &mut JNIEnv) -> jni::errors::Result<()> {
        let message = env.new_string(Self::ACCELERATED_MESSAGE)?;
        log_info(env, &message)
    }
    const ACCELERATED_MESSAGE: &'static str = "Using AVX accelerated SmithWaterman implementation";

    pub fn getAligner(env: &mut JNIEnv, kind: Implementation) -> AlignmentResult<Self> {
        if kind == Implementation::JAVA {
            return Ok(Self::Java);
        }
        let (aligner,message)=match SmithWatermanIntelAligner::new(env){
            Ok(aligner)=>(Self::Intel(aligner),Self::ACCELERATED_MESSAGE),
            Err(AlignmentError::HardwareFeatureException) if kind==Implementation::FASTEST_AVAILABLE=>(Self::Java,"AVX accelerated SmithWaterman implementation is not supported, falling back to the Java implementation"),
            Err(e)=>return Err(e),
        };
        let message = env.new_string(message)?;
        log_info(env, &message)?;
        Ok(aligner)
    }
    /// Rust value API. The caller supplies its JVM, the original binding classes and HTSJDK.
    pub fn align<'j>(
        &mut self,
        env: &mut JNIEnv<'j>,
        reference: &[u8],
        alternate: &[u8],
        p: Parameters,
        s: OverhangStrategy,
    ) -> AlignmentResult<SmithWatermanAlignment<'j>> {
        // Construct the original SWParameters first, preserving its value validation.
        let params = parameters(env, p)?;
        match self {
            Self::Intel(i) => {
                let strategy = jstrategy(env, s)?;
                let reference = env.byte_array_from_slice(reference)?;
                let alternate = env.byte_array_from_slice(alternate)?;
                i.align(env, &reference, &alternate, &params, &strategy)
            }
            Self::Java => {
                let start = nano_time(env)?;
                if reference.is_empty() || alternate.is_empty() {
                    return throw_java(env,"java/lang/IllegalArgumentException","Non-null, non-empty sequences are required for the Smith-Waterman calculation");
                }
                let aligned = match smith_waterman::align(reference, alternate, p, s) {
                    Ok(a) => a,
                    Err(e) => return throw_java(env, "java/lang/IllegalStateException", e),
                };
                let text: JString = env.new_string(aligned.cigar_string())?;
                let result = cigar(env, &text, aligned.alignment_offset)?;
                let total = JAVA_TIME.load(Ordering::Relaxed);
                let duration = nano_time(env)?.wrapping_sub(start);
                JAVA_TIME.store(total.wrapping_add(duration), Ordering::Relaxed);
                Ok(result)
            }
        }
    }
    pub fn close(&mut self, env: &mut JNIEnv) -> AlignmentResult<()> {
        match self {
            Self::Java => Ok(close_log(
                env,
                "Total compute time in java Smith-Waterman : %.2f sec",
                JAVA_TIME.load(Ordering::Relaxed),
            )?),
            Self::Intel(i) => i.close(env),
        }
    }
}

/// Preserve the raw CIGAR, including terminal deletions, for assembly.
/// AlignmentUtils' read realignment builder removes terminal deletions, so
/// it must not be used before the assembly-specific trimming steps.
pub(crate) fn alignAssembly(
    env: &mut JNIEnv,
    aligner: Option<&mut SmithWatermanAligner>,
    reference: &[u8],
    alternate: &[u8],
    parameters: Parameters,
    strategy: OverhangStrategy,
) -> crate::reference_types::HtsResult<smith_waterman::Alignment> {
    use crate::{instance_method::invoke, reference_types::Failure};
    use smith_waterman::{Alignment, CigarElement, Operator};

    let Some(aligner) = aligner else {
        // Standalone graph APIs without a JVM-backed aligner.
        return smith_waterman::align(reference, alternate, parameters, strategy)
            .map_err(crate::kmer::invalid);
    };
    env.with_local_frame(32, |env| {
        let result = aligner
            .align(env, reference, alternate, parameters, strategy)
            .map_err(|error| Failure(3, error.to_string()))?;
        let raw = result.getCigar();
        let count = invoke!(env, raw, "numCigarElements", "()I", &[])?.i()?;
        let mut cigar = Vec::with_capacity(count as usize);
        for i in 0..count {
            let e = invoke!(
                env, raw, "getCigarElement", "(I)Lhtsjdk/samtools/CigarElement;", &[i.into()]
            )?.l()?;
            let length = invoke!(env, &e, "getLength", "()I", &[])?.i()?;
            let op = invoke!(env, &e, "getOperator", "()Lhtsjdk/samtools/CigarOperator;", &[])?.l()?;
            let token = env.call_static_method(
                "htsjdk/samtools/CigarOperator", "enumToCharacter",
                "(Lhtsjdk/samtools/CigarOperator;)B", &[(&op).into()],
            )?.b()? as u8;
            let operator = match token {
                b'M' => Operator::Match,
                b'I' => Operator::Insertion,
                b'D' => Operator::Deletion,
                b'S' => Operator::SoftClip,
                _ => return Err(Failure(3, format!(
                    "java.lang.IllegalStateException: Unexpected Smith-Waterman CIGAR operator {}",
                    char::from(token)
                ))),
            };
            cigar.push(CigarElement { length: length as usize, operator });
            env.delete_local_ref(op)?;
            env.delete_local_ref(e)?;
        }
        Ok(Alignment {
            cigar,
            alignment_offset: result.getAlignmentOffset(),
        })
    })
}
