//! Java-facing adapter for the native GATK Smith-Waterman kernel.

use gatk_rs::smith_waterman::{align, Operator, OverhangStrategy, Parameters};
use jni::objects::{JByteArray, JClass};
use jni::sys::{jint, jintArray, jlong};
use jni::JNIEnv;
use std::panic::{catch_unwind, AssertUnwindSafe};
use std::ptr;
use std::sync::atomic::{AtomicU64, Ordering};

static CALLS: [AtomicU64; 4] = [const { AtomicU64::new(0) }; 4];

enum BridgeError {
    Invalid(&'static str),
    Jni(jni::errors::Error),
}

impl From<jni::errors::Error> for BridgeError {
    fn from(error: jni::errors::Error) -> Self {
        Self::Jni(error)
    }
}

fn align_arrays(
    env: &mut JNIEnv<'_>,
    reference: JByteArray<'_>,
    alternate: JByteArray<'_>,
    parameters: Parameters,
    strategy_code: i32,
) -> Result<jintArray, BridgeError> {
    let strategy = match strategy_code {
        0 => OverhangStrategy::SoftClip,
        1 => OverhangStrategy::Ignore,
        2 => OverhangStrategy::Indel,
        3 => OverhangStrategy::LeadingIndel,
        _ => return Err(BridgeError::Invalid("unknown overhang strategy")),
    };
    let reference = env.convert_byte_array(reference)?;
    let alternate = env.convert_byte_array(alternate)?;
    let result =
        align(&reference, &alternate, parameters, strategy).map_err(BridgeError::Invalid)?;
    // Java receives a signed offset followed by (length, CIGAR operator) pairs.
    let packed_len = i32::try_from(1 + 2 * result.cigar.len())
        .map_err(|_| BridgeError::Invalid("alignment CIGAR exceeds Java array size"))?;
    let mut packed = Vec::with_capacity(packed_len as usize);
    packed.push(result.alignment_offset);
    for element in result.cigar {
        packed.push(
            i32::try_from(element.length)
                .map_err(|_| BridgeError::Invalid("CIGAR element exceeds Java integer range"))?,
        );
        packed.push(match element.operator {
            Operator::Match => 0,
            Operator::Insertion => 1,
            Operator::Deletion => 2,
            Operator::SoftClip => 3,
        });
    }
    let output = env.new_int_array(packed_len)?;
    env.set_int_array_region(&output, 0, &packed)?;
    CALLS[strategy_code as usize].fetch_add(1, Ordering::Relaxed);
    Ok(output.into_raw())
}

#[no_mangle]
pub extern "system" fn Java_org_broadinstitute_hellbender_utils_smithwaterman_SmithWatermanJavaAligner_alignNative(
    mut env: JNIEnv<'_>,
    _class: JClass<'_>,
    reference: JByteArray<'_>,
    alternate: JByteArray<'_>,
    match_value: jint,
    mismatch: jint,
    gap_open: jint,
    gap_extend: jint,
    strategy_code: jint,
) -> jintArray {
    let parameters = Parameters::new(match_value, mismatch, gap_open, gap_extend);
    let result = catch_unwind(AssertUnwindSafe(|| {
        align_arrays(&mut env, reference, alternate, parameters, strategy_code)
    }));
    match result {
        Ok(Ok(packed)) => packed,
        Ok(Err(BridgeError::Invalid(message))) => {
            let _ = env.throw_new("java/lang/IllegalArgumentException", message);
            ptr::null_mut()
        }
        Ok(Err(BridgeError::Jni(error))) => {
            // Preserve JVM exceptions such as OutOfMemoryError.
            if matches!(env.exception_check(), Ok(false)) {
                let _ = env.throw_new("java/lang/IllegalStateException", error.to_string());
            }
            ptr::null_mut()
        }
        Err(_) => {
            let _ = env.throw_new(
                "java/lang/IllegalStateException",
                "Rust Smith-Waterman panicked",
            );
            ptr::null_mut()
        }
    }
}

#[no_mangle]
pub extern "system" fn Java_org_broadinstitute_hellbender_utils_smithwaterman_SmithWatermanJavaAligner_callsNative(
    _env: JNIEnv<'_>,
    _class: JClass<'_>,
    strategy_code: jint,
) -> jlong {
    CALLS
        .get(strategy_code as usize)
        .map_or(-1, |count| count.load(Ordering::Relaxed) as jlong)
}
