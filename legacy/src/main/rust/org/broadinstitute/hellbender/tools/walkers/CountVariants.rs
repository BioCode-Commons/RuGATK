//! CountVariants.apply and onTraversalSuccess from GATK 4.7.0.0.
use std::process::{ExitCode, ExitStatus};

fn launch(args: &[impl AsRef<std::ffi::OsStr>]) -> Result<ExitStatus, String> {
    crate::htsjdk_io::variant_command()?
        .arg("CountVariants")
        .args(args)
        .status()
        .map_err(|e| format!("Cannot start the variant reader: {e}"))
}

pub fn run(args: &[String]) -> Result<(), String> {
    let status = launch(args)?;
    if status.success() {
        Ok(())
    } else {
        Err(format!("CountVariants exited with {status}"))
    }
}
pub fn run_cli(args: &[String]) -> ExitCode {
    run_cli_os(args)
}

pub fn run_cli_os(args: &[impl AsRef<std::ffi::OsStr>]) -> ExitCode {
    match launch(args) {
        Ok(status) => ExitCode::from(
            status
                .code()
                .and_then(|c| u8::try_from(c).ok())
                .unwrap_or(1),
        ),
        Err(message) => {
            eprintln!("{message}");
            ExitCode::FAILURE
        }
    }
}

#[cfg(feature = "htsjdk-jni")]
mod native {
    use crate::{
        feature_data_source, optional_text_output, reference_types::HtsResult,
        simple_interval::SimpleInterval,
    };
    use jni::JNIEnv;
    use std::process::ExitCode;
    #[derive(Default)]
    struct CountVariants {
        count: i64,
    }
    impl crate::variant_walker::VariantWalker for CountVariants {
        fn apply(
            &mut self,
            _env: &mut JNIEnv,
            _variant: &jni::objects::JObject,
            _location: &SimpleInterval,
        ) -> HtsResult<()> {
            self.count = self.count.wrapping_add(1);
            Ok(())
        }
    }
    impl CountVariants {
        #[allow(non_snake_case)]
        fn onTraversalSuccess(&self, env: &mut JNIEnv, output: Option<&str>) -> HtsResult<()> {
            optional_text_output::print(env, output, &self.count.to_string())?;
            println!("Tool returned:\n{}", self.count);
            Ok(())
        }
    }
    fn execute(
        env: &mut JNIEnv,
        args: &[impl AsRef<std::ffi::OsStr>],
        include_conditional: &mut bool,
    ) -> HtsResult<()> {
        let Some(options) = crate::variant_walker::arguments::parse(
            env,
            "CountVariants",
            args,
            false,
            include_conditional,
        )?
        else {
            return Ok(());
        };
        let mut counter = CountVariants::default();
        if let Some(reference) = options.reference.as_deref() {
            crate::reference_file_source::with_reference(env, reference, |env, reader| {
                let dict = crate::reference_types::dictionary(env, reader)?;
                feature_data_source::iterator_with_reference(
                    env,
                    options.input()?,
                    &options.intervals,
                    &mut counter,
                    &dict,
                    options.disable_validation,
                )
            })?;
        } else {
            feature_data_source::iterator(env, options.input()?, &options.intervals, &mut counter)?;
        }
        counter.onTraversalSuccess(env, options.output.as_deref())
    }
    pub fn run_worker(env: &mut JNIEnv, args: &[String]) -> ExitCode {
        run_worker_os(env, args)
    }

    pub fn run_worker_os(env: &mut JNIEnv, args: &[impl AsRef<std::ffi::OsStr>]) -> ExitCode {
        let mut include_conditional = true;
        match execute(env, args, &mut include_conditional) {
            Ok(()) => ExitCode::SUCCESS,
            Err(err) => {
                crate::command_line_program::report(env, "CountVariants", err, include_conditional)
            }
        }
    }
}
#[cfg(feature = "htsjdk-jni")]
pub use native::{run_worker, run_worker_os};
