//! Path-backed, whitespace-trimming XReadLines iterator used by the VQSR tranche reader.
#![allow(non_snake_case)]
use crate::{
    java_stack_trace::{AtJavaSite, Site},
    reference_types::{Failure, HtsResult},
};
use jni::{
    objects::{JObject, JString, JThrowable},
    JNIEnv,
};
fn site(method: &'static str, line: i32) -> Site {
    Site::new(
        "org.broadinstitute.hellbender.utils.text.XReadLines",
        method,
        "XReadLines.java",
        line,
    )
}
pub(crate) struct XReadLines<'a> {
    reader: &'a JObject<'a>,
    nextLine: Option<String>,
}
impl<'a> XReadLines<'a> {
    pub(crate) fn new(env: &mut JNIEnv, reader: &'a JObject<'a>) -> HtsResult<Self> {
        let nextLine = Self::readNextLine(env, reader).map_err(|e| {
            Self::wrapReadException(
                env,
                e,
                "<init>",
                89,
                91,
                &[site("<init>", 73), site("<init>", 62), site("<init>", 54)],
            )
        })?;
        Ok(Self { reader, nextLine })
    }
    fn readNextLine(env: &mut JNIEnv, reader: &JObject) -> HtsResult<Option<String>> {
        loop {
            let line = env.with_local_frame(6, |env| -> HtsResult<Option<String>> {
                let s = env
                    .call_method(reader, "readLine", "()Ljava/lang/String;", &[])
                    .at(env, site("readNextLine", 130))?
                    .l()?;
                if s.is_null() {
                    return Ok(None);
                }
                let s = JString::from(
                    env.call_method(s, "trim", "()Ljava/lang/String;", &[])?
                        .l()?,
                );
                let val: String = env.get_string(&s)?.into();
                Ok(Some(val))
            })?;
            if !line.as_ref().is_some_and(String::is_empty) {
                return Ok(line);
            }
        }
    }
    fn wrapReadException(
        env: &mut JNIEnv,
        error: Failure,
        method: &'static str,
        source_line: i32,
        catch_line: i32,
        callers: &[Site],
    ) -> Failure {
        let result = (|| -> HtsResult<Failure> {
            let error = site(method, source_line).propagates(env, error);
            if !env.exception_check()? {
                return Ok(error);
            }
            let cause = env.exception_occurred()?;
            env.exception_clear()?;
            if env.is_instance_of(&cause, "java/io/IOException")? {
                let wrapper = env.new_object(
                    "java/lang/IllegalArgumentException",
                    "(Ljava/lang/Throwable;)V",
                    &[(&cause).into()],
                )?;
                site(method, catch_line).attach(env, &wrapper)?;
                env.throw(JThrowable::from(wrapper))?;
            } else {
                env.throw(cause)?;
                return Ok(error);
            }
            let mut error = error;
            for s in callers {
                error = s.propagates(env, error);
            }
            Ok(error)
        })();
        result.unwrap_or_else(|e| e)
    }
    pub(crate) fn next(&mut self, env: &mut JNIEnv) -> HtsResult<Option<String>> {
        let Some(result) = self.nextLine.take() else {
            return Ok(None);
        };
        self.nextLine = Self::readNextLine(env, self.reader)
            .map_err(|e| Self::wrapReadException(env, e, "next", 152, 162, &[site("next", 33)]))?;
        if self.nextLine.is_none() {
            env.call_method(self.reader, "close", "()V", &[])
                .map_err(|e| {
                    Self::wrapReadException(env, e.into(), "next", 156, 162, &[site("next", 33)])
                })?;
        }
        Ok(Some(result))
    }
}
