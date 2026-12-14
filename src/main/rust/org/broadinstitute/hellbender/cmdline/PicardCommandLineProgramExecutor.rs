//! GATK's executor for the Picard command-line program supplied by the release.
#![allow(non_snake_case)]
use crate::picard_non_zero_exit_exception::PicardNonZeroExitException;
use crate::reference_types::{text, Failure, HtsResult};
use jni::objects::{JObject, JObjectArray};
use jni::JNIEnv;
use std::convert::Infallible;

pub struct PicardCommandLineProgramExecutor<'local> {
    picard_command_line_program: JObject<'local>,
}

impl<'local> PicardCommandLineProgramExecutor<'local> {
    pub fn new(picard_command_line_program: JObject<'local>) -> Self {
        Self { picard_command_line_program }
    }

    pub fn validateArgs(&self, env: &mut JNIEnv, argv: &JObjectArray) -> jni::errors::Result<bool> {
        let parser = env.call_method(&self.picard_command_line_program, "getCommandLineParser",
            "()Lorg/broadinstitute/barclay/argparser/CommandLineParser;", &[])?.l()?;
        let output = env.get_static_field("java/lang/System", "out", "Ljava/io/PrintStream;")?.l()?;
        env.call_method(parser, "parseArguments", "(Ljava/io/PrintStream;[Ljava/lang/String;)Z",
            &[(&output).into(), argv.into()])?.z()
    }

    pub fn instanceMain(&self, env: &mut JNIEnv, argv: &JObjectArray)
        -> jni::errors::Result<Result<i32, PicardNonZeroExitException>> {
        let result = env.call_method(&self.picard_command_line_program, "instanceMain",
            "([Ljava/lang/String;)I", &[argv.into()])?.i()?;
        Ok(match PicardNonZeroExitException::new(result) {
            Ok(error) => Err(error),
            Err(_) => Ok(result),
        })
    }

    pub fn doWork(&self, env: &mut JNIEnv) -> HtsResult<Infallible> {
        let class = env.get_object_class(&self.picard_command_line_program)?;
        let name = text(env, class.as_ref(), "getName")?;
        Err(Failure(3, format!("Attempt to call the doWork method on the Picard tool \"{name}\" directly.")))
    }
}
