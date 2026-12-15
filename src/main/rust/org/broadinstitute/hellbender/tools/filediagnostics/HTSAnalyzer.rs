//! Common lifecycle and byte-oriented output for the diagnostic analyzers.
use super::*;
use crate::reference_types::text;
use jni::objects::JThrowable;

pub(super) const IO: &str = "htsjdk/samtools/util/RuntimeIOException";
pub(super) const RUNTIME: &str = "java/lang/RuntimeException";

pub(super) fn wrap<T>(
    env: &mut JNIEnv,
    result: HtsResult<T>,
    kind: &str,
    wrapper: &str,
    site: Site,
) -> HtsResult<T> {
    if result.is_err() {
        if let Some(cause) = exception_if(env, kind)? {
            let exc = env.new_object(wrapper, "(Ljava/lang/Throwable;)V", &[(&cause).into()])?;
            // The catch line belongs to the wrapper only. Both throwables
            // acquire the same enclosing caller frames as they propagate.
            crate::java_stack_trace::add_frames(env, &exc, &[site])?;
            env.throw(JThrowable::from(exc))?;
            return Err(jni::errors::Error::JavaException.into());
        }
    }
    result
}

pub(super) enum HTSAnalyzer<'j> {
    Bai {
        input: JObject<'j>,
        output: JObject<'j>,
    },
    Crai {
        input: JObject<'j>,
        fos: JObject<'j>,
    },
    Cram {
        input: JObject<'j>,
        fos: JObject<'j>,
        limit: i64,
    },
}
fn site(method: &'static str, line: i32) -> Site {
    Site::new(
        "org.broadinstitute.hellbender.tools.filediagnostics.HTSAnalyzer",
        method,
        "HTSAnalyzer.java",
        line,
    )
}
pub(super) fn open<'j>(
    env: &mut JNIEnv<'j>,
    output: &JObject,
    at: Site,
    wrapper: Site,
) -> HtsResult<JObject<'j>> {
    if output.is_null() {
        env.throw_new("java/lang/NullPointerException",
            r#"Cannot invoke "org.broadinstitute.hellbender.engine.GATKPath.toPath()" because "outputPath" is null"#)?;
        return Err(at.propagates(env, jni::errors::Error::JavaException));
    }
    let path = crate::gatk_path::toPath(env, output).at(env, at)?;
    let options = env.new_object_array(0, "java/nio/file/OpenOption", JObject::null())?;
    let stream = env
        .call_static_method(
            "java/nio/file/Files",
            "newOutputStream",
            "(Ljava/nio/file/Path;[Ljava/nio/file/OpenOption;)Ljava/io/OutputStream;",
            &[(&path).into(), (&options).into()],
        )
        .at(env, at)
        .and_then(|v| Ok(v.l()?));
    wrap(env, stream, "java/io/IOException", IO, wrapper)
}
pub(super) fn emitln(
    env: &mut JNIEnv,
    fos: &JObject,
    line: &str,
    site: fn(&'static str, i32) -> Site,
    n: i32,
) -> HtsResult<()> {
    let result = env.with_local_frame(6, |env| -> HtsResult<()> {
        let s = env.new_string(line)?;
        let bytes = env.call_method(s, "getBytes", "()[B", &[])?.l()?;
        env.call_method(fos, "write", "([B)V", &[(&bytes).into()])
            .at(env, site("emitln", n))?;
        env.call_method(fos, "write", "(I)V", &[10.into()])
            .at(env, site("emitln", n + 1))?;
        Ok(())
    });
    wrap(
        env,
        result,
        "java/io/IOException",
        RUNTIME,
        site("emitln", n + 3),
    )
}
fn setLevel(env: &mut JNIEnv, name: &str) -> HtsResult<()> {
    let level = env
        .get_static_field(
            "htsjdk/samtools/util/Log$LogLevel",
            name,
            "Lhtsjdk/samtools/util/Log$LogLevel;",
        )?
        .l()?;
    env.call_static_method(
        "htsjdk/samtools/util/Log",
        "setGlobalLogLevel",
        "(Lhtsjdk/samtools/util/Log$LogLevel;)V",
        &[(&level).into()],
    )?;
    Ok(())
}
impl HTSAnalyzer<'_> {
    pub(super) fn analyze(&mut self, env: &mut JNIEnv) -> HtsResult<()> {
        setLevel(env, "ERROR")?;
        match self {
            Self::Bai { input, output } => bai_analyzer::doAnalysis(env, input, output),
            Self::Crai { input, fos } => crai_analyzer::doAnalysis(env, input, fos),
            Self::Cram { input, fos, limit } => cram_analyzer::doAnalysis(env, input, fos, *limit),
        }
        .at(env, site("analyze", 28))?;
        match self {
            Self::Bai { .. } => program::system_line(env, "out", ""),
            Self::Crai { fos, .. } => emitln(env, fos, "", crai_analyzer::site, 30),
            Self::Cram { fos, .. } => emitln(env, fos, "", cram_analyzer::site, 57),
        }
        .at(env, site("analyze", 29))?;
        setLevel(env, "DEBUG")
    }
    pub(super) fn close(self, env: &mut JNIEnv) -> HtsResult<()> {
        let (stream, at) = match self {
            Self::Bai { .. } => return Ok(()),
            Self::Crai { fos, .. } => (fos, crai_analyzer::site("close", 53)),
            Self::Cram { fos, .. } => (fos, cram_analyzer::site("close", 51)),
        };
        env.call_method(stream, "close", "()V", &[]).at(env, at)?;
        Ok(())
    }
}
pub(super) fn forEach(
    env: &mut JNIEnv,
    collection: &JObject,
    mut action: impl FnMut(&mut JNIEnv, &JObject) -> HtsResult<()>,
) -> HtsResult<()> {
    let iter = env
        .call_method(collection, "iterator", "()Ljava/util/Iterator;", &[])?
        .l()?;
    while env.call_method(&iter, "hasNext", "()Z", &[])?.z()? {
        env.with_local_frame(24, |env| -> HtsResult<()> {
            let entry = env
                .call_method(&iter, "next", "()Ljava/lang/Object;", &[])?
                .l()?;
            action(env, &entry)
        })?;
    }
    Ok(())
}
pub(super) fn asString(env: &mut JNIEnv, obj: &JObject) -> HtsResult<String> {
    text(env, obj, "toString")
}
