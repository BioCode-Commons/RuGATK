use jni::{
    errors::{Error, Result},
    objects::JObject,
    JNIEnv,
};

// One binding per call site. The name and descriptor belong to the cache,
// so an ID cannot accidentally be reused for a different overload.
pub(crate) struct InstanceMethod {
    name: &'static str,
    descriptor: &'static str,
    first: std::sync::OnceLock<(
        jni::objects::WeakRef,
        jni::objects::JMethodID,
        jni::signature::TypeSignature,
    )>,
}
impl InstanceMethod {
    pub(crate) const fn new(name: &'static str, descriptor: &'static str) -> Self {
        Self {
            name,
            descriptor,
            first: std::sync::OnceLock::new(),
        }
    }

    pub(crate) fn call<'j, 'r, const N: usize>(
        &self,
        env: &mut JNIEnv<'j>,
        receiver: impl AsRef<JObject<'r>>,
        args: &[jni::objects::JValue; N],
    ) -> Result<jni::objects::JValueOwned<'j>> {
        use jni::signature::{JavaType, TypeSignature};
        let receiver = receiver.as_ref();
        if receiver.is_null() {
            return Err(Error::NullPtr("call_method obj argument"));
        }
        let class = env.auto_local(env.get_object_class(receiver)?);
        if self.first.get().is_none() {
            let signature = TypeSignature::from_str(self.descriptor)?;
            let id = env.get_method_id(&*class, self.name, self.descriptor)?;
            if let Some(owner) = env.new_weak_ref(&*class)? {
                let _ = self.first.set((owner, id, signature));
            }
        }
        if let Some((owner, id, sig)) = self.first.get() {
            if owner.is_same_object(env, &*class)? {
                // Match JNIEnv::call_method's arity and primitive/reference checks.
                if sig.args.len() != N
                    || !sig.args.iter().zip(args).all(|(ty, value)| match ty {
                        JavaType::Primitive(p) => value.primitive_type() == Some(*p),
                        JavaType::Object(_) | JavaType::Array(_) => {
                            value.primitive_type().is_none()
                        }
                        JavaType::Method(_) => false,
                    })
                {
                    return Err(Error::InvalidArgList(sig.clone()));
                }
                let raw = args.map(|v| v.as_jni());
                // SAFETY: the receiver keeps its exact class live, and both
                // argument checks and return type use the ID's descriptor.
                return unsafe { env.call_method_unchecked(receiver, *id, sig.ret.clone(), &raw) };
            }
        }
        // A different implementation or class loader needs its own lookup.
        env.call_method(receiver, self.name, self.descriptor, args)
    }
}

macro_rules! invoke {
    ($env:expr,$obj:expr,$name:literal,$sig:literal,$args:expr $(,)?) => {{
        static METHOD: $crate::instance_method::InstanceMethod =
            $crate::instance_method::InstanceMethod::new($name, $sig);
        METHOD.call($env, $obj, $args)
    }};
}
pub(crate) use invoke;
