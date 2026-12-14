use super::boundary;
use gatk_rs::{fisher_exact_test, fisher_strand};
use jni::{objects::{JClass, JDoubleArray, JIntArray, ReleaseMode}, JNIEnv};

#[no_mangle]
pub extern "system" fn Java_org_rugatk_bindings_Annotations_fisherSupport(
    _env: JNIEnv, _class: JClass, m: i32, n: i32, k: i32,
) -> i64 {
    let (lo, hi) = fisher_exact_test::support(m, n, k);
    (i64::from(lo) << 32) | i64::from(hi as u32)
}

#[no_mangle]
pub extern "system" fn Java_org_rugatk_bindings_Annotations_fisherTail(
    env: JNIEnv, _class: JClass, logds: JDoubleArray, observed: f64, log10_e: f64,
) -> i32 {
    boundary(env, 0, |env| {
        // SAFETY: IndexRange.mapToDouble has just allocated this private array. The
        // Java caller has suspended and there is no other outstanding elements guard.
        let mut elements = unsafe { env.get_array_elements(&logds, ReleaseMode::CopyBack)? };
        Ok(fisher_exact_test::twoSidedPValue(&mut elements, observed, log10_e) as i32)
    })
}

#[no_mangle]
pub extern "system" fn Java_org_rugatk_bindings_Annotations_fisherScale(
    _env: JNIEnv, _class: JClass, a: i32, b: i32, c: i32, d: i32,
) -> f64 {
    fisher_strand::normFactor([a, b, c, d])
}

#[no_mangle]
pub extern "system" fn Java_org_rugatk_bindings_Annotations_fisherScaledRow(
    _env: JNIEnv, _class: JClass, first: i32, second: i32, factor: f64,
) -> i64 {
    let [left, right] = fisher_strand::normalizeContingencyTable([first, second], factor);
    (i64::from(left) << 32) | i64::from(right as u32)
}

#[no_mangle]
pub extern "system" fn Java_org_rugatk_bindings_Annotations_fisherAddExact(
    env: JNIEnv, _class: JClass, first: i32, counts: JIntArray,
) -> i64 {
    boundary(env, 0, |env| {
        // SAFETY: this read-only borrow does not overlap a native mutable borrow.
        // The JVM already accessed element zero and validated the nonempty array.
        let elements = unsafe { env.get_array_elements(&counts, ReleaseMode::NoCopyBack)? };
        Ok(match fisher_strand::addExact(first, &elements[1..]) {
            Ok(sum) => i64::from(sum as u32),
            // Overflow implies both operands are nonzero and have the same sign.
            Err((left, right)) => (i64::from(left) << 32) | i64::from(right as u32),
        })
    })
}
