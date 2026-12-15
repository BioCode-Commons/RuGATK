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
pub(crate) fn add_frames(env: &mut JNIEnv, throwable: &JObject, frames: &[Site]) -> HtsResult<()> {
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

pub(crate) const SHOULD_NEVER_REACH_HERE: &str =
    "org.broadinstitute.hellbender.exceptions.GATKException$ShouldNeverReachHereException";

thread_local! { static RESOURCE_EXCEPTION: std::cell::RefCell<Option<Option<(jni::objects::GlobalRef, String)>>> = const { std::cell::RefCell::new(None) }; }

/// Keep the actual throwable when a try-with-resources body and close can both fail.
pub(crate) fn capture_diagnostic<T>(
    body: impl FnOnce() -> T,
) -> (T, Option<(jni::objects::GlobalRef, String)>) {
    RESOURCE_EXCEPTION.with(|slot| {
        let previous = slot.replace(Some(None));
        let result = body();
        (result, slot.replace(previous).flatten())
    })
}

/// Frames created for Rust read-walker methods belong to the same application
/// loader and module as GATK's JVM-visible UserException. On JDK 17 the
/// Throwable API exposes that loader even though printStackTrace omits it.
fn prepare_writer_throwable(env: &mut JNIEnv, thrown: &JObject) -> HtsResult<()> {
    let bean = env.find_class("com/sun/management/HotSpotDiagnosticMXBean")?;
    let control = env.call_static_method("java/lang/management/ManagementFactory", "getPlatformMXBean",
        "(Ljava/lang/Class;)Ljava/lang/management/PlatformManagedObject;", &[(&bean).into()])?.l()?;
    let mut option = |name: &str| -> HtsResult<String> {
        let name = env.new_string(name)?;
        let value = env.call_method(&control, "getVMOption",
            "(Ljava/lang/String;)Lcom/sun/management/VMOption;", &[(&name).into()])?.l()?;
        text(env, &value, "getValue")
    };
    let limit = if option("StackTraceInThrowable")? == "false" {
        0
    } else {
        match option("MaxJavaStackTraceDepth")?.parse::<i32>() {
            Ok(0) => i32::MAX,
            Ok(depth) => depth,
            Err(_) => return Err("Invalid MaxJavaStackTraceDepth".into()),
        }
    };
    let class = env.find_class("org/broadinstitute/hellbender/exceptions/UserException")?;
    let loader = env.call_method(&class, "getClassLoader", "()Ljava/lang/ClassLoader;", &[])?.l()?;
    let loader_name = env.call_method(&loader, "getName", "()Ljava/lang/String;", &[])?.l()?;
    let visited = env.new_object("java/util/IdentityHashMap", "()V", &[])?;
    visit_graph(env, thrown, &visited, &mut |env, node| {
        let frames = JObjectArray::from(env.call_method(node, "getStackTrace",
            "()[Ljava/lang/StackTraceElement;", &[])?.l()?);
        let count = env.get_array_length(&frames)?.min(limit);
        let stack = env.new_object_array(count, "java/lang/StackTraceElement", JObject::null())?;
        for i in 0..count {
            let frame = env.get_object_array_element(&frames, i)?;
            let frame = env.auto_local(frame);
            if text(env, &frame, "getClassName")?.starts_with("org.broadinstitute.hellbender.")
                && env.call_method(&frame, "getClassLoaderName", "()Ljava/lang/String;", &[])?.l()?.is_null()
            {
                // These are our own Site::element instances built from the four-argument
                // constructor. The JDK computes its own display flags from the defining class.
                env.set_field(&frame, "classLoaderName", "Ljava/lang/String;", (&loader_name).into())?;
                env.set_field(&frame, "declaringClassObject", "Ljava/lang/Class;", (&class).into())?;
                env.call_method(&frame, "computeFormat", "()V", &[])?;
            }
            env.set_object_array_element(&stack, i, &frame)?;
        }
        env.call_method(node, "setStackTrace", "([Ljava/lang/StackTraceElement;)V", &[(&stack).into()])?;
        Ok(())
    })
}

pub(crate) fn finish_writer_resource(
    env: &mut JNIEnv,
    result: HtsResult<()>,
    primary: Option<(jni::objects::GlobalRef, String)>,
    closed: HtsResult<()>,
    secondary: Option<(jni::objects::GlobalRef, String)>,
) -> HtsResult<()> {
    if result.is_ok() && closed.is_ok() { return Ok(()); }
    if let Some((thrown, _)) = &primary { prepare_writer_throwable(env, thrown.as_obj())?; }
    if let Some((thrown, _)) = &secondary { prepare_writer_throwable(env, thrown.as_obj())?; }
    if let (Some((thrown, _)), Some((other, _))) = (&primary, &secondary) {
        env.call_method(thrown, "addSuppressed", "(Ljava/lang/Throwable;)V", &[other.as_obj().into()])?;
    }
    let source = if result.is_err() { primary } else { secondary };
    let failure = result.and(closed);
    let (Some((thrown, logical_class)), Err(error)) = (source, &failure) else { return failure; };
    let original = env.new_local_ref(&thrown)?;
    env.throw(jni::objects::JThrowable::from(original))?;
    let rendered = diagnostic(env, Failure(error.0, logical_class), &[]);
    if error.0 == 2 {
        let reason = text(env, thrown.as_obj(), "getMessage")?;
        return Err(crate::reference_types::DetailedFailure(2, reason, Some(rendered.1)));
    }
    Err(rendered)
}

pub(crate) fn diagnostic(env: &mut JNIEnv, error: Failure, frames: &[Site]) -> Failure {
    if !env.exception_check().unwrap_or(false) {
        return frames.iter().fold(error, |e, site| site.native(e));
    }
    let rendered = (|| -> HtsResult<String> {
        extend_pending(env, frames)?;
        let throwable = env.exception_occurred()?;
        env.exception_clear()?;
        RESOURCE_EXCEPTION.with(|slot| -> HtsResult<()> {
            if let Some(target) = slot.borrow_mut().as_mut() {
                *target = Some((env.new_global_ref(&throwable)?, error.1.clone()));
            }
            Ok(())
        })?;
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
            GATK_EXCEPTION | READ_ATTRIBUTE_TYPE_MISMATCH | SHOULD_NEVER_REACH_HERE | crate::user_exception::BadTempDir::CLASS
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

/// Java try-with-resources preserves a primary failure and suppresses a failed close.
pub(crate) fn with_close<'j, T>(
    env: &mut JNIEnv<'j>,
    stream: &JObject,
    close_lines: (Site, Site),
    body: impl FnOnce(&mut JNIEnv<'j>) -> HtsResult<T>,
) -> HtsResult<T> {
    let outcome = body(env);
    let pending = if env.exception_check()? {
        let exc = env.exception_occurred()?;
        env.exception_clear()?;
        Some(exc)
    } else {
        None
    };
    let close_line = if outcome.is_ok() {
        close_lines.0
    } else {
        close_lines.1
    };
    let close = env
        .call_method(stream, "close", "()V", &[])
        .at(env, close_line);
    if let Some(primary) = pending {
        if env.exception_check()? {
            let suppressed = env.exception_occurred()?;
            env.exception_clear()?;
            env.call_method(
                &primary,
                "addSuppressed",
                "(Ljava/lang/Throwable;)V",
                &[(&suppressed).into()],
            )?;
        }
        env.throw(primary)?;
    } else if outcome.is_err() && close.is_err() && env.exception_check()? {
        env.exception_clear()?;
    }
    match outcome {
        Ok(v) => {
            close?;
            Ok(v)
        }
        Err(err) => Err(err),
    }
}
