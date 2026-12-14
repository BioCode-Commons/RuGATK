use gatk_rs::frdbqd_utils::{
    computeForwardHomopolymerAdjustment, computeReverseHomopolymerAdjustment, Direction,
};
use jni::{objects::{JByteArray, JClass}, JNIEnv};

fn adjustment(env: JNIEnv, reference: JByteArray, offset: i32, error: i8, direction: Direction) -> f64 {
    super::boundary(env, 0.0, |env| {
        let length = if reference.is_null() { None } else { Some(env.get_array_length(&reference)?) };
        let Some(window) = direction.reference_window(offset, length) else {
            return Ok(-1.0);
        };
        if window.is_empty() {
            return Ok(0.0);
        }
        // Borrow no Java heap pointer, allocate no heap buffer, and copy at most four bytes.
        let mut bases = [0; 4];
        let used = (window.end - window.start) as usize;
        let slice = &mut bases[..used];
        env.get_byte_array_region(&reference, window.start, slice)?;
        Ok(match direction {
            Direction::Forward => computeForwardHomopolymerAdjustment(slice, error),
            Direction::Reverse => computeReverseHomopolymerAdjustment(slice, error),
        })
    })
}

#[no_mangle]
pub extern "system" fn Java_org_rugatk_bindings_Annotations_bqdForward(
    env: JNIEnv, _class: JClass, reference: JByteArray, offset: i32, error: i8,
) -> f64 {
    adjustment(env, reference, offset, error, Direction::Forward)
}

#[no_mangle]
pub extern "system" fn Java_org_rugatk_bindings_Annotations_bqdReverse(
    env: JNIEnv, _class: JClass, reference: JByteArray, offset: i32, error: i8,
) -> f64 {
    adjustment(env, reference, offset, error, Direction::Reverse)
}
