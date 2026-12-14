//! GATK 4.7.0.0 AlleleSpecificAnnotationData. JDK callbacks execute in their
//! original Java caller so an overridden List or Stream observes the same stack.
#![allow(non_snake_case)]

use jni::{
    errors::{Error, Result},
    objects::{GlobalRef, JClass, JFieldID, JMethodID, JObject, JValue, WeakRef},
    signature::ReturnType,
    sys::jvalue,
    JNIEnv,
};
use std::sync::OnceLock;

const OWNER: &str = "org/broadinstitute/hellbender/tools/walkers/annotator/allelespecific/AlleleSpecificAnnotationData";
const PARENT: &str =
    "org/broadinstitute/hellbender/tools/walkers/annotator/allelespecific/ReducibleAnnotationData";

struct Members {
    owner: WeakRef,
    parent: WeakRef,
    attribute_map: JFieldID,
    allele_list: JFieldID,
    ref_allele: JFieldID,
    parent_set_map: JMethodID,
    hash_map: GlobalRef,
    hash_map_init: JMethodID,
}

impl Members {
    fn resolve(env: &mut JNIEnv) -> Result<Self> {
        let owner = env.find_class(OWNER)?;
        let parent = env.find_class(PARENT)?;
        let map = env.find_class("java/util/HashMap")?;
        Ok(Self {
            owner: env.new_weak_ref(&owner)?.ok_or(Error::NullPtr(OWNER))?,
            parent: env.new_weak_ref(&parent)?.ok_or(Error::NullPtr(PARENT))?,
            attribute_map: env.get_field_id(&parent, "attributeMap", "Ljava/util/Map;")?,
            allele_list: env.get_field_id(&owner, "alleleList", "Ljava/util/List;")?,
            ref_allele: env.get_field_id(
                &owner,
                "refAllele",
                "Lhtsjdk/variant/variantcontext/Allele;",
            )?,
            parent_set_map: env.get_method_id(&parent, "setAttributeMap", "(Ljava/util/Map;)V")?,
            // HashMap is defined by the bootstrap class loader.
            hash_map: env.new_global_ref(&map)?,
            hash_map_init: env.get_method_id(&map, "<init>", "()V")?,
        })
    }
}

// The receiver's live, final class keeps its members valid while the IDs are
// used. The cached weak identity leaves application class loaders collectible.
fn with_members<'j, R>(
    env: &mut JNIEnv<'j>,
    this: &JObject,
    call: impl FnOnce(&mut JNIEnv<'j>, &Members) -> Result<R>,
) -> Result<R> {
    static FIRST: OnceLock<Members> = OnceLock::new();
    let receiver = env.get_object_class(this)?;
    if let Some(cached) = FIRST.get() {
        if cached.owner.is_same_object(env, &receiver)? {
            return call(env, cached);
        }
    }
    let members = Members::resolve(env)?;
    match FIRST.set(members) {
        Ok(()) => call(env, FIRST.get().expect("initialized member cache")),
        Err(members) => call(env, &members),
    }
}

#[derive(Debug)]
pub enum ConstructorAction {
    InitializeAttributeMap,
    ForEachPutNull,
    StoreInputList,
    FindAndStoreReference,
    CheckRefAlleles,
}

/// The installer emits the JDK dispatches and final-field writes in this order
/// after super(inputData), preserving the original Java caller and line number.
pub const fn new() -> [ConstructorAction; 5] {
    use ConstructorAction::*;
    [
        InitializeAttributeMap,
        ForEachPutNull,
        StoreInputList,
        FindAndStoreReference,
        CheckRefAlleles,
    ]
}

pub fn initializeAttributeMap(env: &mut JNIEnv, this: &JObject) -> Result<()> {
    with_members(env, this, |env, members| {
        let class: &JClass = members.hash_map.as_obj().into();
        // The bootstrap HashMap and its ()V constructor were resolved together.
        let map = unsafe { env.new_object_unchecked(class, members.hash_map_init, &[]) }?;
        env.set_field_unchecked(this, members.attribute_map, JValue::Object(&map))
    })
}

/// The original JDK Stream supplies this long. The Java caller constructs the
/// selected exception at its original source line.
pub fn checkRefAlleles(ref_count: i64) -> i32 {
    if ref_count > 1 {
        1
    } else if ref_count == 0 {
        2
    } else {
        0
    }
}

/// The Java caller passes exactly this reference to Collections.unmodifiableList.
pub fn getAlleles<'j>(env: &mut JNIEnv<'j>, this: &JObject) -> Result<JObject<'j>> {
    with_members(env, this, |env, m| {
        env.get_field_unchecked(this, m.allele_list, ReturnType::Object)?
            .l()
    })
}

pub fn getRefAllele<'j>(env: &mut JNIEnv<'j>, this: &JObject) -> Result<JObject<'j>> {
    with_members(env, this, |env, m| {
        env.get_field_unchecked(this, m.ref_allele, ReturnType::Object)?
            .l()
    })
}

pub fn setAttributeMap(env: &mut JNIEnv, this: &JObject, map: &JObject) -> Result<()> {
    with_members(env, this, |env, members| {
        let parent = JClass::from(
            members
                .parent
                .upgrade_local(env)?
                .ok_or(Error::NullPtr(PARENT))?,
        );
        let raw = env.get_native_interface();
        // JNI's nonvirtual call implements super.setAttributeMap(inputMap).
        // This parent and its resolved method accept precisely one Map.
        unsafe {
            let call = (**raw)
                .CallNonvirtualVoidMethodA
                .ok_or(Error::NullPtr("CallNonvirtualVoidMethodA"))?;
            call(
                raw,
                this.as_raw(),
                parent.as_raw(),
                members.parent_set_map.into_raw(),
                [jvalue { l: map.as_raw() }].as_ptr(),
            );
        }
        if env.exception_check()? {
            Err(Error::JavaException)
        } else {
            Ok(())
        }
    })
}
