//! CountVariants.apply and onTraversalSuccess from GATK 4.7.0.0.
use std::process::ExitCode;

#[cfg(all(feature = "native-genotypes", not(feature = "htsjdk-jni")))]
#[path = "CountVariants/native.rs"]
mod jvm_free;
#[cfg(all(feature = "native-genotypes", not(feature = "htsjdk-jni")))]
pub use jvm_free::{run, run_cli_os};

#[cfg(any(feature = "htsjdk-jni", not(feature = "native-genotypes")))]
fn launch(args: &[impl AsRef<std::ffi::OsStr>]) -> Result<std::process::ExitStatus, String> {
    crate::htsjdk_io::variant_command()?
        .arg("CountVariants")
        .args(args)
        .status()
        .map_err(|e| format!("Cannot start the variant reader: {e}"))
}

#[cfg(any(feature = "htsjdk-jni", not(feature = "native-genotypes")))]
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

#[cfg(any(feature = "htsjdk-jni", not(feature = "native-genotypes")))]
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
    use jni::{objects::{GlobalRef, JObject}, JNIEnv};
    use std::process::ExitCode;
    const OWNER: &str = "org.broadinstitute.hellbender.tools.walkers.CountVariants";

    struct CountVariants<'a> {
        reference: Option<&'a str>,
        count: i64,
        missing_filtering_intervals: bool,
        progress: crate::progress_meter::ProgressMeter,
        reads: Option<(GlobalRef, bool)>,
        master: Option<GlobalRef>,
    }
    impl crate::variant_walker::VariantWalker for CountVariants<'_> {
        fn genomicsDBOptions(&self) -> Option<feature_data_source::GenomicsDBOptions<'_>> {
            Some(feature_data_source::GenomicsDBOptions {
                reference: self.reference,
                ..Default::default()
            })
        }

        fn readDictionary(&self) -> Option<(GlobalRef, bool)> {
            self.reads.clone()
        }
        fn masterDictionary(&self) -> Option<GlobalRef> {
            self.master.clone()
        }
        fn onTraversalStart(&mut self, env: &mut JNIEnv, _header: &JObject) -> HtsResult<()> {
            if self.missing_filtering_intervals {
                return Err(crate::gatk_tool::missingOutputFilteringIntervals());
            }
            crate::command_line_program::toolInfo(env, OWNER, "Done initializing engine")?;
            self.progress.start(env)
        }
        fn apply(
            &mut self,
            env: &mut JNIEnv,
            _variant: &JObject,
            location: &SimpleInterval,
        ) -> HtsResult<()> {
            self.count = self.count.wrapping_add(1);
            self.progress.update(env, |_| {
                Ok(Some((location.getContig().to_owned(), location.getStart())))
            })
        }
    }
    impl CountVariants<'_> {
        #[allow(non_snake_case)]
        fn onTraversalSuccess(&self, env: &mut JNIEnv, output: Option<&str>) -> HtsResult<i64> {
            optional_text_output::print(env, output, &self.count.to_string())?;
            Ok(self.count)
        }
    }
    fn execute(
        env: &mut JNIEnv,
        args: &[impl AsRef<std::ffi::OsStr>],
        include_conditional: &mut bool,
    ) -> HtsResult<()> {
        let mut result = None;
        crate::variant_walker_base::writer_arguments::run_with_optional_text_output(
            env,
            args,
            include_conditional,
            "CountVariants",
            OWNER,
            |env, ctx| {
                let options = ctx.options;
                let mut counter = CountVariants {
                    reference: options.reference.as_deref(),
                    count: 0,
                    missing_filtering_intervals: ctx.mode != crate::interval_filtering_vcf_writer::Mode::Anywhere
                        && !options.intervals.intervalsSpecified(),
                    progress: ctx.progress,
                    reads: ctx.reads,
                    master: ctx.master,
                };
                feature_data_source::iterator_with_reference(
                    env,
                    options.input()?,
                    &options.intervals,
                    &mut counter,
                    ctx.reference_dictionary,
                    options.disable_validation,
                )?;
                counter.progress.stop(env)?;
                result = Some(counter.onTraversalSuccess(env, options.output.as_deref())?);
                Ok(())
            },
        )?;
        if let Some(count) = result {
            println!("Tool returned:\n{count}");
        }
        Ok(())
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
