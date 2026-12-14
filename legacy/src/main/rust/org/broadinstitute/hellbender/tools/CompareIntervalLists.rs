//! Command-line comparison of two interval lists, following GATK 4.7.0.0.
use std::process::ExitCode;

pub fn run_cli(args: &[String]) -> ExitCode {
    let run = crate::htsjdk_io::reference_reader_command().and_then(|mut worker| {
        worker
            .arg("CompareIntervalLists")
            .args(args)
            .status()
            .map_err(|e| e.to_string())
    });
    match run {
        Ok(status) => ExitCode::from(
            status
                .code()
                .and_then(|c| u8::try_from(c).ok())
                .unwrap_or(1),
        ),
        Err(e) => {
            eprintln!("{e}");
            ExitCode::FAILURE
        }
    }
}

#[cfg(feature = "htsjdk-jni")]
#[allow(non_snake_case)]
mod native {
    use crate::{
        genome_loc::GenomeLoc,
        interval_utils::{equateIntervals, parseIntervalArguments, sortAndMergeIntervals},
        reference_file_source::with_reference,
        reference_types::{dictionary, pending, text, Failure, HtsResult},
    };
    use jni::{objects::JObject, JNIEnv};
    use std::process::ExitCode;

    fn getGenomeLocs(env: &mut JNIEnv, dict: &JObject, input: &str) -> HtsResult<Vec<GenomeLoc>> {
        let locations = parseIntervalArguments(env, dict, input)?;
        Ok(sortAndMergeIntervals(locations, true))
    }

    fn doWork(env: &mut JNIEnv, reference: &str, first: &str, second: &str) -> HtsResult<()> {
        let dict = with_reference(env, reference, |env, reader| dictionary(env, reader))?;
        let master = getGenomeLocs(env, &dict, first)?;
        let test = getGenomeLocs(env, &dict, second)?;
        let difference = equateIntervals(master, test, |loc| {
            if loc == GenomeLoc::UNMAPPED {
                return Ok("unmapped".into());
            }
            let rec = env
                .call_method(
                    &dict,
                    "getSequence",
                    "(I)Lhtsjdk/samtools/SAMSequenceRecord;",
                    &[loc.index.into()],
                )?
                .l()?;
            Ok(loc.toString(&text(env, &rec, "getSequenceName")?))
        })?;
        if let Some(message) = difference {
            return Err(Failure(2, format!("Intervals are not equal: \n{message}")));
        }
        println!("Intervals are equal\nTool returned:\n0");
        Ok(())
    }

    fn execute(env: &mut JNIEnv, args: &[String]) -> HtsResult<()> {
        let (mut first, mut second, mut reference) = (None, None, None);
        let mut args = args.iter();
        while let Some(option) = args.next() {
            let key = option.strip_prefix("--").or_else(|| option.strip_prefix('-'))
                .ok_or_else(|| Failure(1, format!("Illegal argument value: Positional arguments were provided ',{option}}}' but no positional argument is defined for this tool.")))?;
            if key.contains('=') {
                return Err(Failure(
                    1,
                    format!("Can't parse option name containing an embedded '=' ({key})"),
                ));
            }
            let (slot, name) = match key {
                "L" => (&mut first, "L"),
                "L2" => (&mut second, "L2"),
                "reference" | "R" => (&mut reference, "R/reference"),
                _ => return Err(Failure(1, format!("{key} is not a recognized option"))),
            };
            let value = args
                .next()
                .ok_or_else(|| Failure(1, format!("Option {key} requires an argument")))?;
            if slot.replace(value.as_str()).is_some() {
                return Err(Failure(1, format!("Illegal argument value: Argument '{name}' cannot be specified more than once.")));
            }
        }
        let missing = |name| {
            Failure(
                1,
                format!("Argument {name} was missing: Argument '{name}' is required"),
            )
        };
        let first = first.ok_or_else(|| missing("L"))?;
        let second = second.ok_or_else(|| missing("L2"))?;
        let reference = reference.ok_or_else(|| missing("reference"))?;
        doWork(env, reference, first, second)
    }

    pub fn run_worker(env: &mut JNIEnv, args: &[String]) -> ExitCode {
        match execute(env, args).map_err(|e| pending(env, e)) {
            Ok(()) => ExitCode::SUCCESS,
            Err(crate::reference_types::DetailedFailure(code, message, _)) => {
                if code < 3 {
                    eprintln!("A USER ERROR has occurred: {message}");
                } else {
                    eprintln!("{message}");
                }
                ExitCode::from(code)
            }
        }
    }
}
#[cfg(feature = "htsjdk-jni")]
pub use native::run_worker;
