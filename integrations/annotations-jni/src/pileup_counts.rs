use gatk_rs::{math_utils, pileup_summary, read_pileup};
use jni::{
    objects::{JClass, JIntArray},
    JNIEnv,
};

#[no_mangle]
pub extern "system" fn Java_org_rugatk_bindings_Annotations_countPileupBases(
    env: JNIEnv,
    _class: JClass,
    output: JIntArray,
    packed: i64,
    length: i32,
) {
    super::boundary(env, (), |env| {
        if !(1..=8).contains(&length) {
            env.throw_new("java/lang/IllegalArgumentException", "Invalid packed base count")?;
            return Ok(());
        }
        // The JVM supplies the existing four-counter result array and packs up to eight
        // observed non-deletion bases in arrival order, oldest in the highest used byte.
        let mut counts = [0; 4];
        env.get_int_array_region(&output, 0, &mut counts)?;
        for &base in &packed.to_be_bytes()[8 - length as usize..] {
            read_pileup::countBase(&mut counts, base);
        }
        env.set_int_array_region(&output, 0, &counts)
    })
}

#[no_mangle]
pub extern "system" fn Java_org_rugatk_bindings_Annotations_pileupTotalAndOther(
    env: JNIEnv,
    _class: JClass,
    counts: JIntArray,
    alternate: i32,
    reference: i32,
) -> i64 {
    super::boundary(env, 0, |env| {
        // getBaseCounts is virtual. An overriding method can return an array of any length.
        let length = env.get_array_length(&counts)?;
        let mut values = [0; 32];
        let mut sum = 0i64;
        let mut start = 0;
        while start < length {
            let n = (length - start).min(values.len() as i32);
            let chunk = &mut values[..n as usize];
            env.get_int_array_region(&counts, start, chunk)?;
            sum += math_utils::sum_ints(chunk);
            start += n;
        }
        let total = sum as i32;
        let other = pileup_summary::otherAltsCount(total, alternate, reference);
        Ok((i64::from(total) << 32) | i64::from(other as u32))
    })
}

// CollectF1R2Counts binds these symbols as a JVM agent before enum-keyed histograms
// are created. No JVMTI hooks or event subscriptions are needed.
#[no_mangle]
pub extern "system" fn Agent_OnLoad(
    _vm: *mut jni::sys::JavaVM,
    _options: *mut std::ffi::c_char,
    _reserved: *mut std::ffi::c_void,
) -> i32 {
    jni::sys::JNI_OK
}

#[no_mangle]
pub extern "system" fn Java_org_rugatk_Pileup_countPileupBases(
    env: JNIEnv, class: JClass, output: JIntArray, packed: i64, length: i32,
) {
    Java_org_rugatk_bindings_Annotations_countPileupBases(
        env, class, output, packed, length,
    )
}

#[no_mangle]
pub extern "system" fn Java_org_broadinstitute_hellbender_utils_read_ReadUtils_samplesFromReadGroups<'j>(
    env: JNIEnv<'j>,
    _class: JClass,
    samples: jni::objects::JObject<'j>,
    groups: jni::objects::JObject<'j>,
) -> jni::sys::jobject {
    super::object_result(env, |env| gatk_rs::read_utils::get_samples_with_accessor(
        env, samples, groups, "org/broadinstitute/hellbender/utils/read/ReadUtils",
    ))
}
