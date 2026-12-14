//! Typed accesses to the installed RawGtTypes bridge, scoped to its defining class.
use jni::{
    errors::{Error, Result},
    objects::{JClass, JObject, JStaticMethodID, WeakRef},
    signature::{Primitive, ReturnType},
    sys::jvalue,
    JNIEnv,
};
use std::sync::OnceLock;

const CLASS: &str = "org/rugatk/bindings/RawGtTypes";

#[derive(Clone, Copy)]
struct Methods {
    next_data: JStaticMethodID,
    as_list: JStaticMethodID,
    integer: JStaticMethodID,
    count_list: JStaticMethodID,
    append_value: JStaticMethodID,
}

pub(crate) struct RawGtTypes<'j> {
    class: JClass<'j>,
    methods: Methods,
}

impl<'j> RawGtTypes<'j> {
    pub fn resolve(env: &mut JNIEnv<'j>) -> Result<Self> {
        static FIRST: OnceLock<(WeakRef, Methods)> = OnceLock::new();
        let class = env.find_class(CLASS)?;
        if let Some((owner, methods)) = FIRST.get() {
            if owner.is_same_object(env, &class)? {
                return Ok(Self { class, methods: *methods });
            }
        }
        let methods = Methods {
            next_data: env.get_static_method_id(&class, "nextData", "(Ljava/util/Iterator;)Ljava/lang/Object;")?,
            as_list: env.get_static_method_id(&class, "asList", "(Ljava/lang/Object;)Ljava/util/List;")?,
            integer: env.get_static_method_id(&class, "integer", "(Ljava/lang/Object;I)I")?,
            count_list: env.get_static_method_id(&class, "countList", "(III)Ljava/util/List;")?,
            append_value: env.get_static_method_id(&class, "appendValue", "(Ljava/lang/StringBuilder;Ljava/lang/Object;)V")?,
        };
        if FIRST.get().is_none() {
            let owner = env.new_weak_ref(&class)?.ok_or(Error::NullPtr(CLASS))?;
            let _ = FIRST.set((owner, methods));
        }
        Ok(Self { class, methods })
    }

    // The strong local class reference outlives these calls. Each ID was
    // resolved against that exact class and only used with its declared ABI.
    pub fn next_data<'a>(&self, env: &mut JNIEnv<'a>, iter: &JObject) -> Result<JObject<'a>> {
        unsafe {
            env.call_static_method_unchecked(&self.class, self.methods.next_data, ReturnType::Object,
                &[jvalue { l: iter.as_raw() }])
        }?.l()
    }

    pub fn as_list<'a>(&self, env: &mut JNIEnv<'a>, value: &JObject) -> Result<JObject<'a>> {
        unsafe {
            env.call_static_method_unchecked(&self.class, self.methods.as_list, ReturnType::Object,
                &[jvalue { l: value.as_raw() }])
        }?.l()
    }

    pub fn integer(&self, env: &mut JNIEnv, list: &JObject, index: i32) -> Result<i32> {
        unsafe {
            env.call_static_method_unchecked(&self.class, self.methods.integer,
                ReturnType::Primitive(Primitive::Int), &[jvalue { l: list.as_raw() }, jvalue { i: index }])
        }?.i()
    }

    pub fn count_list<'a>(&self, env: &mut JNIEnv<'a>, values: [i32; 3]) -> Result<JObject<'a>> {
        let args = values.map(|i| jvalue { i });
        unsafe {
            env.call_static_method_unchecked(&self.class, self.methods.count_list, ReturnType::Object, &args)
        }?.l()
    }

    pub fn append_value(&self, env: &mut JNIEnv, builder: &JObject, value: &JObject) -> Result<()> {
        unsafe {
            env.call_static_method_unchecked(&self.class, self.methods.append_value,
                ReturnType::Primitive(Primitive::Void),
                &[jvalue { l: builder.as_raw() }, jvalue { l: value.as_raw() }])
        }?.v()
    }
}
