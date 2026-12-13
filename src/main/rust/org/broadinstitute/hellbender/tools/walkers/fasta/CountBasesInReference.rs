//! CountBasesInReference.apply and onTraversalSuccess.
use std::process::ExitCode;

fn launch(args: &[String]) -> Result<std::process::ExitStatus, String> {
    crate::htsjdk_io::reference_reader_command()?
        .arg("CountBasesInReference")
        .args(args)
        .status()
        .map_err(|e| format!("Cannot start the reference worker: {e}"))
}

pub fn run(args: &[String]) -> Result<(), String> {
    let status = launch(args)?;
    if status.success() {
        Ok(())
    } else {
        Err(format!("CountBasesInReference exited with {status}"))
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
        Err(error) => {
            eprintln!("{error}");
            ExitCode::FAILURE
        }
    }
}

#[cfg(feature = "htsjdk-jni")]
mod native {
    use crate::{
        interval_argument_collection::IntervalArgumentCollection,
        optional_text_output,
        reference_types::{pending, Failure, HtsResult},
        reference_walker,
    };
    use jni::JNIEnv;
    use std::fmt::Write;
    use std::process::ExitCode;

    fn apply(counts: &mut [i64; 256], bases: &[u8]) -> HtsResult<()> {
        for &base in bases {
            if base > 127 {
                return Err(Failure(
                    3,
                    "reference base exceeds signed array index".into(),
                ));
            }
            let n = &mut counts[usize::from(base)];
            *n = n.wrapping_add(1);
        }
        Ok(())
    }

    #[allow(non_snake_case)]
    fn onTraversalSuccess(
        env: &mut JNIEnv,
        counts: &[i64; 256],
        output: Option<&str>,
    ) -> HtsResult<()> {
        let mut text = String::new();
        for (i, &n) in counts.iter().enumerate() {
            if n > 0 {
                writeln!(text, "{} : {n}", char::from(i as u8)).expect("writing to String");
            }
        }
        optional_text_output::print(env, output, &text)?;
        print!("{text}");
        println!("Tool returned:\n0");
        Ok(())
    }

    fn execute(env: &mut JNIEnv, args: &[String]) -> HtsResult<()> {
        let mut reference = None;
        let mut output = None;
        let mut options = IntervalArgumentCollection::default();
        let mut args = args.iter();
        while let Some(arg) = args.next() {
            let (flag, inline) = arg
                .split_once('=')
                .map_or((arg.as_str(), None), |(k, v)| (k, Some(v)));
            let raw = inline
                .or_else(|| args.next().map(String::as_str))
                .filter(|s| !s.is_empty())
                .ok_or_else(|| Failure(1, format!("{flag} requires a value")))?;
            let key = flag
                .strip_prefix("--")
                .or_else(|| flag.strip_prefix('-'))
                .unwrap_or("");
            let bad = || {
                let (short, name, kind) = match key {
                    "ip" | "interval-padding" => ("ip", "interval-padding", "Integer"),
                    "ixp" | "interval-exclusion-padding" => {
                        ("ixp", "interval-exclusion-padding", "Integer")
                    }
                    "imr" | "interval-merging-rule" => {
                        ("imr", "interval-merging-rule", "IntervalMergingRule")
                    }
                    "isr" | "interval-set-rule" => ("isr", "interval-set-rule", "IntervalSetRule"),
                    _ => ("", key, "String"),
                };
                let duplicate = match short {
                    "ip" => options.intervalPadding.is_some(),
                    "ixp" => options.intervalExclusionPadding.is_some(),
                    "imr" => options.intervalMergingRule.is_some(),
                    "isr" => options.intervalSetRule.is_some(),
                    _ => false,
                };
                let reason = if duplicate {
                    format!("Illegal argument value: Argument '{short}/{name}' cannot be specified more than once.")
                } else if kind == "Integer" {
                    format!("Argument {name} has a bad value: {raw}. Failure constructing 'Integer' from the string '{raw}'.")
                } else {
                    let allowed = if kind == "IntervalMergingRule" {
                        "ALL, OVERLAPPING_ONLY"
                    } else {
                        "UNION, INTERSECTION"
                    };
                    format!("Argument {name} has a bad value: {raw}. '{raw}' is not a valid value for {kind}. Allowed values are Possible values: {{{allowed}}} ")
                };
                Failure(1, reason)
            };
            match key {
                "R" | "reference" if reference.is_none() => reference = Some(raw),
                "O" | "output" if output.is_none() => output = Some(raw),
                "L" | "intervals" => options.intervalStrings.push(raw.to_owned()),
                "XL" | "exclude-intervals" => options.excludeIntervalStrings.push(raw.to_owned()),
                "ip" | "interval-padding" if options.intervalPadding.is_none() => {
                    options.intervalPadding = Some(raw.parse().map_err(|_| bad())?)
                }
                "ixp" | "interval-exclusion-padding"
                    if options.intervalExclusionPadding.is_none() =>
                {
                    options.intervalExclusionPadding = Some(raw.parse().map_err(|_| bad())?)
                }
                "isr" | "interval-set-rule" if options.intervalSetRule.is_none() => {
                    options.intervalSetRule = Some(raw.parse().map_err(|_| bad())?)
                }
                "imr" | "interval-merging-rule" if options.intervalMergingRule.is_none() => {
                    options.intervalMergingRule = Some(raw.parse().map_err(|_| bad())?)
                }
                "ip"
                | "interval-padding"
                | "ixp"
                | "interval-exclusion-padding"
                | "imr"
                | "interval-merging-rule"
                | "isr"
                | "interval-set-rule" => return Err(bad()),
                _ => {
                    return Err(Failure(
                        1,
                        format!("unsupported or duplicate argument {flag}"),
                    ))
                }
            }
        }
        let reference =
            reference.ok_or_else(|| Failure(1, "a reference (-R) is required".into()))?;
        let mut counts = [0; 256];
        reference_walker::traverse(env, reference, &options, |bases| apply(&mut counts, bases))?;
        onTraversalSuccess(env, &counts, output)
    }

    pub fn run_worker(env: &mut JNIEnv, args: &[String]) -> ExitCode {
        match execute(env, args).map_err(|e| pending(env, e)) {
            Ok(()) => ExitCode::SUCCESS,
            Err(Failure(code @ (1 | 2), message)) => {
                eprintln!("A USER ERROR has occurred: {message}");
                ExitCode::from(code)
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
