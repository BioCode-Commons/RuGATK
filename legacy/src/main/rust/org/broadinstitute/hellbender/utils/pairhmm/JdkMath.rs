//! Elementary math supplied by an existing JVM through JNI.
//!
//! With the `jdk-math` Cargo feature, create a `jni::JavaVM` or obtain one
//! from a Java caller. Construct `Log10Math::new(JdkMath::new(&vm)?)` once
//! on each scoring thread, and pass it to `log10_likelihood_with_math`.
//! This backend needs the matching JDK runtime. GATK classes are unnecessary.

use jni::errors::Result;
use jni::objects::{GlobalRef, JStaticMethodID, JValue};
use jni::signature::{Primitive, ReturnType};
use jni::sys::jvalue;
use jni::{AttachGuard, JavaVM};
use std::cell::{Cell, RefCell};

/// Thread-affine JNI handle for the JDK math operations used by scalar PairHMM.
pub struct JdkMath<'vm> {
    env: RefCell<AttachGuard<'vm>>,
    class: GlobalRef,
    pow: JStaticMethodID,
    log10: JStaticMethodID,
    log1p: JStaticMethodID,
    pub(super) inv_ln10: f64,
    failed: Cell<bool>,
}

impl<'vm> JdkMath<'vm> {
    pub fn new(vm: &'vm JavaVM) -> Result<Self> {
        let mut env = vm.attach_current_thread()?;
        let local = env.find_class("java/lang/Math")?;
        let class = env.new_global_ref(&local)?;
        env.delete_local_ref(local)?;
        let pow = env.get_static_method_id(&class, "pow", "(DD)D")?;
        let log10 = env.get_static_method_id(&class, "log10", "(D)D")?;
        let log1p = env.get_static_method_id(&class, "log1p", "(D)D")?;
        let ln10 = env
            .call_static_method(&class, "log", "(D)D", &[JValue::Double(10.0)])?
            .d()?;
        Ok(Self {
            env: RefCell::new(env),
            class,
            pow,
            log10,
            log1p,
            inv_ln10: 1.0 / ln10,
            failed: Cell::new(false),
        })
    }

    fn call(&self, method: JStaticMethodID, args: &[jvalue]) -> f64 {
        if self.failed.get() {
            return f64::NAN;
        }
        // SAFETY: new() resolved the ID and each fixed double signature against
        // this class. Only the three matching call sites below supply arguments.
        // The global class reference and thread's attachment outlive every call.
        let value = unsafe {
            self.env.borrow_mut().call_static_method_unchecked(
                &self.class,
                method,
                ReturnType::Primitive(Primitive::Double),
                args,
            )
        }
        .and_then(|value| value.d());
        match value {
            Ok(x) => x,
            Err(_) => {
                self.failed.set(true);
                f64::NAN
            }
        }
    }

    pub(crate) fn pow10(&self, x: f64) -> f64 {
        self.call(self.pow, &[jvalue { d: 10.0 }, jvalue { d: x }])
    }
    pub(crate) fn log10(&self, x: f64) -> f64 {
        self.call(self.log10, &[jvalue { d: x }])
    }
    pub(super) fn log1p(&self, x: f64) -> f64 {
        self.call(self.log1p, &[jvalue { d: x }])
    }

    pub(crate) fn check(&self) -> std::result::Result<(), &'static str> {
        if self.failed.get() {
            Err("java.lang.Math invocation failed")
        } else {
            Ok(())
        }
    }
}
