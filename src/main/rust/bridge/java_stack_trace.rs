//! Restore caller locations across JNI when a ported GATK method propagates a Java exception.
//! External frames, exception identity, causes and suppressed exceptions come from the running JVM.
use crate::reference_types::{text, Failure, HtsResult};
use jni::{
    objects::{JObject, JObjectArray},
    JNIEnv,
};

#[derive(Clone, Copy)]
pub(crate) struct Site {
    module: Option<&'static str>,
    pub class: &'static str,
    pub method: &'static str,
    pub file: &'static str,
    pub line: i32,
}

impl Site {
    pub(crate) const fn new(
        class: &'static str,
        method: &'static str,
        file: &'static str,
        line: i32,
    ) -> Self {
        Self {
            module: None,
            class,
            method,
            file,
            line,
        }
    }

    pub(crate) const fn java_base(
        class: &'static str,
        method: &'static str,
        file: &'static str,
        line: i32,
    ) -> Self {
        Self {
            module: Some("java.base"),
            ..Self::new(class, method, file, line)
        }
    }

    pub(crate) fn element<'j>(self, env: &mut JNIEnv<'j>) -> HtsResult<JObject<'j>> {
        let owner = env.new_string(self.class)?;
        let method = env.new_string(self.method)?;
        let file = env.new_string(self.file)?;
        if let Some(module) = self.module {
            let module = env.new_string(module)?;
            let null = JObject::null();
            return Ok(env.new_object("java/lang/StackTraceElement",
                "(Ljava/lang/String;Ljava/lang/String;Ljava/lang/String;Ljava/lang/String;Ljava/lang/String;Ljava/lang/String;I)V",
                &[(&null).into(), (&module).into(), (&null).into(), (&owner).into(), (&method).into(), (&file).into(), self.line.into()])?);
        }
        Ok(env.new_object(
            "java/lang/StackTraceElement",
            "(Ljava/lang/String;Ljava/lang/String;Ljava/lang/String;I)V",
            &[
                (&owner).into(),
                (&method).into(),
                (&file).into(),
                self.line.into(),
            ],
        )?)
    }    // Java callback invocations already carry a native frame at the true position of the call.
    // Replace that frame while preserving the actual JDK provider and stream frames around it.
    /// Attach the catch location to the newly constructed wrapper only; the lower cause retains its throw site.
    pub(crate) fn attach(self,env:&mut JNIEnv,throwable:&JObject)->HtsResult<()> {
        add_frames(env,throwable,&[self])
    }
    pub(crate) fn callback_frame(self, env: &mut JNIEnv, throwable: &JObject) -> HtsResult<()> {
        let stack = JObjectArray::from(
            env.call_method(
                throwable,
                "getStackTrace",
                "()[Ljava/lang/StackTraceElement;",
                &[],
            )?
            .l()?,
        );
        let length = env.get_array_length(&stack)?;
        for i in 0..length.saturating_sub(1) {
            let frame = env.get_object_array_element(&stack, i)?;
            if !env.call_method(&frame, "isNativeMethod", "()Z", &[])?.z()?
                || text(env, &frame, "getClassName")?
                    != "org.biocodecommons.rugatk.bridge.GATKPathMethods"
                || text(env, &frame, "getMethodName")? != self.method
            {
                continue;
            }
            let original = env.get_object_array_element(&stack, i + 1)?;
            if text(env, &original, "getClassName")? != self.class
                || text(env, &original, "getMethodName")? != self.method
            {
                continue;
            }
            let stack_without_adapter =
                env.new_object_array(length - 1, "java/lang/StackTraceElement", JObject::null())?;
            for dest in 0..length - 1 {
                let item = if dest == i {
                    self.element(env)?
                } else {
                    env.get_object_array_element(&stack, if dest < i { dest } else { dest + 1 })?
                };
                env.set_object_array_element(&stack_without_adapter, dest, item)?;
            }
            env.call_method(
                throwable,
                "setStackTrace",
                "([Ljava/lang/StackTraceElement;)V",
                &[(&stack_without_adapter).into()],
            )?;
            return Ok(());
        }
        add_frames(env, throwable, &[self])
    }
    pub(crate) fn callback_error(self, env: &mut JNIEnv, error: impl Into<Failure>) -> Failure {
        let error = error.into();
        if !env.exception_check().unwrap_or(false) {
            return self.native(error);
        }
        visit_pending(env, |env, exception| self.callback_frame(env, exception))
            .err()
            .unwrap_or(error)
    }
    pub(crate) fn native(self, mut error: Failure) -> Failure {
        use std::fmt::Write;
        // A Rust-only constructor has no JVM. These source locations are supplied at its actual propagation points.
        write!(
            error.1,
            "\n\tat {}{}{}.{}({}:{})",
            self.module.unwrap_or(""), if self.module.is_some() { "/" } else { "" },
            self.class, self.method, self.file, self.line
        )
        .expect("format into String");
        error
    }
    pub(crate) fn propagates(self, env: &mut JNIEnv, error: impl Into<Failure>) -> Failure {
        let error = error.into();
        if !env.exception_check().unwrap_or(false) {
            return self.native(error);
        }
        match extend_pending(env, &[self]) {
            Ok(()) => error,
            Err(failure) => failure,
        }
    }
}

impl Failure {
    pub(crate) fn at_runtime(self, sites:&[Site])->Self{
        if self.0==3 {sites.iter().fold(self,|e,site|site.native(e))} else {self}
    }
}
fn add_frames(env: &mut JNIEnv, throwable: &JObject, frames: &[Site]) -> HtsResult<()> {
    let old = JObjectArray::from(
        env.call_method(
            throwable,
            "getStackTrace",
            "()[Ljava/lang/StackTraceElement;",
            &[],
        )?
        .l()?,
    );
    let count = env.get_array_length(&old)?;
    let new = env.new_object_array(
        count + frames.len() as i32,
        "java/lang/StackTraceElement",
        JObject::null(),
    )?;
    env.call_static_method(
        "java/lang/System",
        "arraycopy",
        "(Ljava/lang/Object;ILjava/lang/Object;II)V",
        &[
            (&old).into(),
            0.into(),
            (&new).into(),
            0.into(),
            count.into(),
        ],
    )?;
    for (i, frame) in frames.iter().enumerate() {
        let element = frame.element(env)?;
        env.set_object_array_element(&new, count + i as i32, element)?;
    }
    env.call_method(
        throwable,
        "setStackTrace",
        "([Ljava/lang/StackTraceElement;)V",
        &[(&new).into()],
    )?;
    Ok(())
}

fn visit_graph(
    env: &mut JNIEnv,
    throwable: &JObject,
    visited: &JObject,
    visit: &mut impl FnMut(&mut JNIEnv, &JObject) -> HtsResult<()>,
) -> HtsResult<()> {
    if throwable.is_null() {
        return Ok(());
    }
    env.with_local_frame(48, |env| -> HtsResult<()> {
        let previous = env
            .call_method(
                visited,
                "put",
                "(Ljava/lang/Object;Ljava/lang/Object;)Ljava/lang/Object;",
                &[throwable.into(), throwable.into()],
            )?
            .l()?;
        if !previous.is_null() {
            return Ok(());
        }
        visit(env, throwable)?;
        let cause = env
            .call_method(throwable, "getCause", "()Ljava/lang/Throwable;", &[])?
            .l()?;
        visit_graph(env, &cause, visited, visit)?;
        let suppressed = JObjectArray::from(
            env.call_method(throwable, "getSuppressed", "()[Ljava/lang/Throwable;", &[])?
                .l()?,
        );
        for i in 0..env.get_array_length(&suppressed)? {
            let child = env.get_object_array_element(&suppressed, i)?;
            let child = env.auto_local(child);
            visit_graph(env, &child, visited, visit)?;
        }
        Ok(())
    })
}

/// Append one captured external frame to every member of the pending throwable graph.
pub(crate) fn append_external(env: &mut JNIEnv, frame: &JObject) -> HtsResult<()> {
    visit_pending(env, |env, t| {
        let old = JObjectArray::from(
            env.call_method(t, "getStackTrace", "()[Ljava/lang/StackTraceElement;", &[])?
                .l()?,
        );
        let len = env.get_array_length(&old)?;
        let new = env.new_object_array(len + 1, "java/lang/StackTraceElement", JObject::null())?;
        env.call_static_method(
            "java/lang/System",
            "arraycopy",
            "(Ljava/lang/Object;ILjava/lang/Object;II)V",
            &[(&old).into(), 0.into(), (&new).into(), 0.into(), len.into()],
        )?;
        env.set_object_array_element(&new, len, frame)?;
        env.call_method(
            t,
            "setStackTrace",
            "([Ljava/lang/StackTraceElement;)V",
            &[(&new).into()],
        )?;
        Ok(())
    })
}
fn extend_pending(env: &mut JNIEnv, frames: &[Site]) -> HtsResult<()> {
    visit_pending(env, |env, throwable| add_frames(env, throwable, frames))
}
pub(crate) fn visit_pending(
    env: &mut JNIEnv,
    mut visit: impl FnMut(&mut JNIEnv, &JObject) -> HtsResult<()>,
) -> HtsResult<()> {
    if env.exception_check()? {
        let throwable = env.exception_occurred()?;
        env.exception_clear()?;
        let visited = env.new_object("java/util/IdentityHashMap", "()V", &[])?;
        visit_graph(env, &throwable, &visited, &mut visit)?;
        env.throw(throwable)?;
    }
    Ok(())
}

// The native catch site has no corresponding Java GATKException class on the production class path.
// Carry its original checked cause on a JDK wrapper and render the Rust-owned type at the boundary.
pub(crate) const GATK_EXCEPTION: &str = "org.broadinstitute.hellbender.exceptions.GATKException";
// Also used by the SplitCRAM member of the shared GATK exception adapter.
#[allow(dead_code)]
pub(crate) fn io_wrapper(env: &mut JNIEnv, cause: &JObject, site: Site) -> HtsResult<Failure> {
    let message = env
        .call_method(cause, "getMessage", "()Ljava/lang/String;", &[])?
        .l()?;
    wrap_native_cause(env, cause, &message, GATK_EXCEPTION, site)
}

pub(crate) const READ_ATTRIBUTE_TYPE_MISMATCH: &str =
    "org.broadinstitute.hellbender.exceptions.GATKException$ReadAttributeTypeMismatch";

pub(crate) fn wrap_native_cause(
    env: &mut JNIEnv,
    cause: &JObject,
    message: &JObject,
    logical_class: &'static str,
    site: Site,
) -> HtsResult<Failure> {
    let wrapper = env.new_object(
        "java/lang/RuntimeException",
        "(Ljava/lang/String;Ljava/lang/Throwable;)V",
        &[message.into(), cause.into()],
    )?;
    add_frames(env, &wrapper, &[site])?;
    env.throw(jni::objects::JThrowable::from(wrapper))?;
    Ok(Failure(3, logical_class.into()))
}

pub(crate) fn diagnostic(env: &mut JNIEnv, error: Failure, frames: &[Site]) -> Failure {
    if !env.exception_check().unwrap_or(false) {
        return frames.iter().fold(error, |e, site| site.native(e));
    }
    let rendered = (|| -> HtsResult<String> {
        extend_pending(env, frames)?;
        let throwable = env.exception_occurred()?;
        env.exception_clear()?;
        let writer = env.new_object("java/io/StringWriter", "()V", &[])?;
        let printer = env.new_object(
            "java/io/PrintWriter",
            "(Ljava/io/Writer;)V",
            &[(&writer).into()],
        )?;
        env.call_method(
            &throwable,
            "printStackTrace",
            "(Ljava/io/PrintWriter;)V",
            &[(&printer).into()],
        )?;
        env.call_method(&printer, "flush", "()V", &[])?;
        let trace = text(env, &writer, "toString")?;
        let trace = trace.strip_suffix('\n').unwrap_or(&trace);
        if matches!(
            error.1.as_str(),
            GATK_EXCEPTION | READ_ATTRIBUTE_TYPE_MISMATCH
        ) {
            let suffix = trace
                .strip_prefix("java.lang.RuntimeException")
                .ok_or("missing native exception wrapper")?;
            Ok(format!("{}{suffix}", error.1))
        } else {
            Ok(trace.into())
        }
    })();
    match rendered {
        Ok(trace) => Failure(error.0, trace),
        Err(failure) => failure,
    }
}

pub(crate) trait AtJavaSite<T> {
    fn at(self, env: &mut JNIEnv, site: Site) -> HtsResult<T>;
    /// Extend a pending JDK throwable without decorating a native GATK user error.
    fn at_pending(self, env: &mut JNIEnv, site: Site) -> HtsResult<T>;
}
impl<T, E: Into<Failure>> AtJavaSite<T> for Result<T, E> {
    fn at(self, env: &mut JNIEnv, site: Site) -> HtsResult<T> {
        self.map_err(|error| site.propagates(env, error))
    }
    fn at_pending(self, env: &mut JNIEnv, site: Site) -> HtsResult<T> {
        self.map_err(|error| {
            let error = error.into();
            if env.exception_check().unwrap_or(false) {
                site.propagates(env, error)
            } else {
                error
            }
        })
    }
}

// Logical Java caller sites are installed for the dynamic extent of their Rust
// equivalents. CLI-only sites are absent when an embedding application calls a tool directly.
thread_local! { static CALLERS: std::cell::RefCell<Vec<Site>> = const { std::cell::RefCell::new(Vec::new()) }; }
pub(crate) struct CallerScope(usize);
impl CallerScope {
    pub(crate) fn enter(sites: &[Site]) -> Self {
        Self(CALLERS.with(|v| {
            let mut stack = v.borrow_mut();
            let previous = stack.len();
            stack.extend_from_slice(sites);
            previous
        }))
    }
    pub(crate) fn frames() -> Vec<Site> {
        CALLERS.with(|v| v.borrow().iter().rev().copied().collect())
    }
}
impl Drop for CallerScope {
    fn drop(&mut self) {
        CALLERS.with(|v| v.borrow_mut().truncate(self.0));
    }
}
