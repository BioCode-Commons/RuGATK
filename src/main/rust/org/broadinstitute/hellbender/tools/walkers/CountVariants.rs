//! CountVariants.apply and onTraversalSuccess from GATK 4.7.0.0.
use std::{
    env,
    path::PathBuf,
    process::{Command, ExitCode, ExitStatus},
};

fn launch(args: &[String]) -> Result<ExitStatus, String> {
    crate::htsjdk_io::check_io_mode()?;
    let worker = match env::var_os("RUGATK_VARIANT_INPUT_BIN") {
        Some(path) => PathBuf::from(path),
        None => env::current_exe()
            .map_err(|e| e.to_string())?
            .with_file_name(format!("gatk-variant-input{}", env::consts::EXE_SUFFIX)),
    };
    Command::new(worker)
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
        feature_data_source,
        interval_argument_collection::IntervalArgumentCollection,
        optional_text_output,
        reference_types::{pending, Failure, HtsResult},
        simple_interval::SimpleInterval,
    };
    use jni::JNIEnv;
    use std::process::ExitCode;
    #[derive(Default)]
    struct CountVariants {
        count: i64,
    }
    impl CountVariants {
        fn apply(&mut self, _variant: &SimpleInterval) {
            self.count = self.count.wrapping_add(1);
        }
        #[allow(non_snake_case)]
        fn onTraversalSuccess(&self, env: &mut JNIEnv, output: Option<&str>) -> HtsResult<()> {
            optional_text_output::print(env, output, &self.count.to_string())?;
            println!("Tool returned:\n{}", self.count);
            Ok(())
        }
    }
    fn execute(env: &mut JNIEnv, args: &[String]) -> HtsResult<()> {
        let mut input = None;
        let mut output = None;
        let mut intervals = IntervalArgumentCollection::default();
        let mut args = args.iter();
        while let Some(arg) = args.next() {
            let (key, inline) = arg
                .split_once('=')
                .map_or((arg.as_str(), None), |(k, v)| (k, Some(v)));
            let val = inline
                .or_else(|| args.next().map(String::as_str))
                .filter(|s| !s.is_empty())
                .ok_or_else(|| Failure(1, format!("{key} requires a value")))?;
            let bad = || Failure(1, format!("Invalid {key} value: {val}"));
            match key {
                "-V" | "--variant" if input.is_none() => input = Some(val),
                "-O" | "--output" if output.is_none() => output = Some(val),
                "-L" | "--intervals" => intervals.intervalStrings.push(val.to_owned()),
                "-XL" | "--exclude-intervals" => {
                    intervals.excludeIntervalStrings.push(val.to_owned())
                }
                "-ip" | "--interval-padding" if intervals.intervalPadding.is_none() => {
                    intervals.intervalPadding = Some(val.parse().map_err(|_| bad())?)
                }
                "-ixp" | "--interval-exclusion-padding"
                    if intervals.intervalExclusionPadding.is_none() =>
                {
                    intervals.intervalExclusionPadding = Some(val.parse().map_err(|_| bad())?)
                }
                "-isr" | "--interval-set-rule" if intervals.intervalSetRule.is_none() => {
                    intervals.intervalSetRule = Some(val.parse().map_err(|_| bad())?)
                }
                "-imr" | "--interval-merging-rule" if intervals.intervalMergingRule.is_none() => {
                    intervals.intervalMergingRule = Some(val.parse().map_err(|_| bad())?)
                }
                _ => {
                    return Err(Failure(
                        1,
                        format!("Unsupported or duplicate argument {key}"),
                    ))
                }
            }
        }
        let input = input.ok_or_else(|| Failure(1, "missing -V/--variant".into()))?;
        let mut counter = CountVariants::default();
        feature_data_source::iterator(env, input, &intervals, |variant| counter.apply(variant))?;
        counter.onTraversalSuccess(env, output)
    }
    pub fn run_worker(env: &mut JNIEnv, args: &[String]) -> ExitCode {
        match execute(env, args).map_err(|e| pending(env, e)) {
            Ok(()) => ExitCode::SUCCESS,
            Err(Failure(2, message)) => {
                eprintln!("A USER ERROR has occurred: {message}");
                ExitCode::from(2)
            }
            Err(Failure(code, message)) => {
                eprintln!("{message}");
                ExitCode::from(code)
            }
        }
    }
}
#[cfg(feature = "htsjdk-jni")]
pub use native::run_worker;
