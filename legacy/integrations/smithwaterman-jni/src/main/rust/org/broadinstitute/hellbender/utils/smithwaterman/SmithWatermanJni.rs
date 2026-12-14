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

const ALIGNER: &str = "org/broadinstitute/hellbender/utils/smithwaterman/SmithWatermanJavaAligner";
const CIGAR_ELEMENT: &str = "htsjdk/samtools/CigarElement";

#[no_mangle]
pub extern "system" fn Java_org_broadinstitute_hellbender_utils_smithwaterman_RustScalarLinkage_strategyCode(
    mut env: JNIEnv,
    _class: JClass,
    value: jint,
) -> jint {
    match value {
        1..=4 => value - 1,
        _ => {
            // The compiler-generated exhaustive enum switch has this fallback.
            if let Ok(error) = env.new_object("java/lang/IncompatibleClassChangeError", "()V", &[])
            {
                let _ = env.throw(jni::objects::JThrowable::from(error));
            }
            0
        }
    }
}

fn alignment_result<'a>(
    env: &mut JNIEnv<'a>,
    packed: jni::objects::JIntArray<'a>,
) -> jni::errors::Result<jni::objects::JObject<'a>> {
    let length = env.get_array_length(&packed)?;
    let mut pairs = vec![0; length as usize];
    env.get_int_array_region(&packed, 0, &mut pairs)?;
    let elements = env.new_object("java/util/ArrayList", "(I)V", &[((length - 1) / 2).into()])?;
    let ops = jni::objects::JObjectArray::from(
        env.get_static_field(ALIGNER, "OPERATORS", "[Lhtsjdk/samtools/CigarOperator;")?
            .l()?,
    );
    let Some((&offset, rest)) = pairs.split_first() else {
        env.throw_new(
            "java/lang/ArrayIndexOutOfBoundsException",
            "missing alignment offset",
        )?;
        return Err(jni::errors::Error::JavaException);
    };
    let (pairs, remainder) = rest.as_chunks::<2>();
    if !remainder.is_empty() {
        env.throw_new(
            "java/lang/ArrayIndexOutOfBoundsException",
            "missing CIGAR operator",
        )?;
        return Err(jni::errors::Error::JavaException);
    }
    for pair in pairs {
        env.with_local_frame(4, |env| -> jni::errors::Result<()> {
            let op = env.get_object_array_element(&ops, pair[1])?;
            let element = env.new_object(
                CIGAR_ELEMENT,
                "(ILhtsjdk/samtools/CigarOperator;)V",
                &[pair[0].into(), (&op).into()],
            )?;
            env.call_method(
                &elements,
                "add",
                "(Ljava/lang/Object;)Z",
                &[(&element).into()],
            )?;
            Ok(())
        })?;
    }
    let cigar = env.new_object(
        "htsjdk/samtools/Cigar",
        "(Ljava/util/List;)V",
        &[(&elements).into()],
    )?;
    env.new_object(
        "org/broadinstitute/hellbender/utils/smithwaterman/SmithWatermanJavaAligner$Result",
        "(Lhtsjdk/samtools/Cigar;I)V",
        &[(&cigar).into(), offset.into()],
    )
}

fn unexpected_jni(env: &mut JNIEnv, err: jni::errors::Error) {
    if matches!(env.exception_check(), Ok(false)) {
        let _ = env.throw_new("java/lang/IllegalStateException", err.to_string());
    }
}

#[no_mangle]
pub extern "system" fn Java_org_broadinstitute_hellbender_utils_smithwaterman_RustScalarLinkage_finish<
    'a,
>(
    mut env: JNIEnv<'a>,
    _class: JClass<'a>,
    packed: jni::objects::JIntArray<'a>,
) -> jni::sys::jobject {
    match alignment_result(&mut env, packed) {
        Ok(result) => result.into_raw(),
        Err(err) => {
            unexpected_jni(&mut env, err);
            ptr::null_mut()
        }
    }
}

fn close(env: &mut JNIEnv) -> jni::errors::Result<()> {
    let name = env.new_string("gatk.rs.sw.counts")?;
    if !env
        .call_static_method(
            "java/lang/Boolean",
            "getBoolean",
            "(Ljava/lang/String;)Z",
            &[(&name).into()],
        )?
        .z()?
    {
        return Ok(());
    }
    let err = env
        .get_static_field("java/lang/System", "err", "Ljava/io/PrintStream;")?
        .l()?;
    let format =
        env.new_string("GATK_RS_SW_COUNTS softclip=%d ignore=%d indel=%d leading_indel=%d%n")?;
    let args = env.new_object_array(4, "java/lang/Object", jni::objects::JObject::null())?;
    for (code, counter) in CALLS.iter().enumerate() {
        let boxed = env
            .call_static_method(
                "java/lang/Long",
                "valueOf",
                "(J)Ljava/lang/Long;",
                &[(counter.load(Ordering::Relaxed) as i64).into()],
            )?
            .l()?;
        env.set_object_array_element(&args, code as i32, boxed)?;
    }
    env.call_method(
        err,
        "printf",
        "(Ljava/lang/String;[Ljava/lang/Object;)Ljava/io/PrintStream;",
        &[(&format).into(), (&args).into()],
    )?;
    Ok(())
}
#[no_mangle]
pub extern "system" fn Java_org_broadinstitute_hellbender_utils_smithwaterman_RustScalarLinkage_close(
    mut env: JNIEnv,
    _class: JClass,
) {
    if let Err(error) = close(&mut env) {
        unexpected_jni(&mut env, error);
    }
}

#[no_mangle]
pub extern "system" fn Java_org_broadinstitute_hellbender_utils_smithwaterman_RustScalarLinkage_missingSequence(
    env: JNIEnv,
    _class: JClass,
    r: JByteArray,
    a: JByteArray,
) -> jni::sys::jboolean {
    (env.get_array_length(&r).unwrap_or(0) == 0
        || a.is_null()
        || env.get_array_length(&a).unwrap_or(0) == 0)
        .into()
}
fn null_parameter(env: &mut JNIEnv) -> jni::errors::Result<()> {
    let message = env.new_string("Null object is not allowed here.")?;
    let thrown = env.new_object(
        "java/lang/IllegalArgumentException",
        "(Ljava/lang/String;)V",
        &[(&message).into()],
    )?;
    let stack = jni::objects::JObjectArray::from(
        env.call_method(
            &thrown,
            "getStackTrace",
            "()[Ljava/lang/StackTraceElement;",
            &[],
        )?
        .l()?,
    );
    let length = env.get_array_length(&stack)?;
    // The Java wrapper and native throw site give the VM the same two physical stack
    // frames as the two upstream Utils.nonNull overloads. Its own backtrace limit,
    // including zero, therefore already determined the correct length.
    if length == 0 {
        return env.throw(jni::objects::JThrowable::from(thrown));
    }
    let owner = env.new_string("org.broadinstitute.hellbender.utils.Utils")?;
    let method = env.new_string("nonNull")?;
    let file = env.new_string("Utils.java")?;
    for (index, line) in [643, 631].into_iter().take(length as usize).enumerate() {
        let frame = env.new_object(
            "java/lang/StackTraceElement",
            "(Ljava/lang/String;Ljava/lang/String;Ljava/lang/String;I)V",
            &[
                (&owner).into(),
                (&method).into(),
                (&file).into(),
                line.into(),
            ],
        )?;
        env.set_object_array_element(&stack, index as i32, frame)?;
    }
    env.call_method(
        &thrown,
        "setStackTrace",
        "([Ljava/lang/StackTraceElement;)V",
        &[(&stack).into()],
    )?;
    env.throw(jni::objects::JThrowable::from(thrown))
}

#[no_mangle]
pub extern "system" fn Java_org_broadinstitute_hellbender_utils_smithwaterman_RustScalarLinkage_throwNullParameter(
    mut env: JNIEnv,
    _class: JClass,
) {
    if let Err(error) = null_parameter(&mut env) {
        unexpected_jni(&mut env, error);
    }
}
