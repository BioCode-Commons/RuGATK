use jni::{objects::{JClass, JIntArray, JObjectArray}, sys::jobject, JNIEnv};

#[no_mangle]
pub extern "system" fn Java_org_rugatk_bindings_Annotations_reorderedSelectAttributes<'j>(
    env: JNIEnv<'j>, _class: JClass<'j>, tokens: JObjectArray<'j>, ordering: JIntArray<'j>,
) -> jobject {
    super::boundary(env, std::ptr::null_mut(), |env| {
        Ok(gatk_rs::select_variants::getReorderedAttributes(env, &tokens, &ordering)?.into_raw())
    })
}
