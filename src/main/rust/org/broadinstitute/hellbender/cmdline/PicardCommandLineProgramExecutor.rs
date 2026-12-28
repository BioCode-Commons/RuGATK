//! GATK's executor for the Picard command-line program supplied by the release.
#![allow(non_snake_case)]
#[cfg(feature = "htsjdk-jni")]
use crate::picard_non_zero_exit_exception::PicardNonZeroExitException;
#[cfg(feature = "htsjdk-jni")]
use crate::reference_types::{text, Failure, HtsResult};
#[cfg(feature = "htsjdk-jni")]
use jni::objects::{JObject, JObjectArray};
#[cfg(feature = "htsjdk-jni")]
use jni::JNIEnv;
#[cfg(feature = "htsjdk-jni")]
use std::convert::Infallible;

#[cfg(feature = "htsjdk-jni")]
pub struct PicardCommandLineProgramExecutor<'local> {
    picard_command_line_program: JObject<'local>,
}

#[cfg(feature = "htsjdk-jni")]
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

// Picard returns its own status on normal completion (including help and
// parse errors). GATK prints that value and maps nonzero statuses to 4.
// An uncaught tool exception follows Main's separate failure path.
#[cfg(feature = "native-picard")]
pub(crate) fn instanceMain(
    name: &str,
    args: impl Iterator<Item = std::ffi::OsString>,
) -> std::process::ExitCode {
    use crate::gkl_bgzf::{with_compression, Level};
    use std::process::ExitCode;

    let decoded: Vec<_> = args.map(rupicard::cli::decode_argument).collect();
    let result = rupicard::cli::run_gatk_with_encoder(name, &decoded, |use_jdk, run| {
        // Picard has already resolved the launcher's defaults and any
        // COMPRESSION_LEVEL override. Preserve the writer's chosen level.
        with_compression(Level::Writer, use_jdk, run)
    });
    match result {
        // On success ViewSam closes its AsciiWriter over System.out before
        // GATK handles the result. A status line would corrupt the SAM stream.
        // Parse failures and help return before that writer is opened.
        Ok(0) if name == "ViewSam" => ExitCode::SUCCESS,
        Ok(code) => {
            println!("Tool returned:\n{code}");
            if code == 0 { ExitCode::SUCCESS } else { ExitCode::from(4) }
        }
        Err(message) => {
            eprintln!("{message}");
            ExitCode::from(3)
        }
    }
}
