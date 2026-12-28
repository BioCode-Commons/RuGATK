//! Command-line comparison of two interval lists, following GATK 4.7.0.0.
use std::process::ExitCode;

#[cfg(all(feature = "jvm-free", not(feature = "htsjdk-jni")))]
pub fn run_cli(args: &[String]) -> ExitCode {
    crate::compare_interval_lists_native::run_os(args)
}

#[cfg(any(not(feature = "jvm-free"), feature = "htsjdk-jni"))]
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
        command_line_program::{self as program, Argument, Cardinality, ScalarCommand},
        genome_loc::GenomeLoc,
        interval_utils::{equateIntervals, parseIntervalArguments, sortAndMergeIntervals},
        reference_file_source::with_reference,
        reference_types::{dictionary, pending, text, Failure, HtsResult},
    };
    use jni::{objects::JObject, JNIEnv};
    use std::process::ExitCode;

    fn getGenomeLocs(env: &mut JNIEnv, dict: &JObject, input: &str) -> HtsResult<Vec<GenomeLoc>> {
        let locations = parseIntervalArguments(env, dict, input, true)?;
        Ok(sortAndMergeIntervals(locations, true))
    }

    fn doWork(env: &mut JNIEnv, reference: &str, first: &str, second: &str) -> HtsResult<()> {
        let dict = with_reference(env, reference, |env, reader| dictionary(env, reader))?;
        let logger = crate::logging_utils::getLogger(env, CompareIntervalLists::OWNER)?;
        if env.call_method(logger, "isDebugEnabled", "()Z", &[])?.z()? {
            crate::genome_loc_parser::logDictionary(env, &dict)?;
        }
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
            let failure = Failure(2, format!("Intervals are not equal: \n{message}"));
            if !crate::main_program::printStackTraceOnUserExceptions(env)? {
                return Err(failure);
            }
            use crate::java_stack_trace::Site;
            const PROGRAM: &str = "org.broadinstitute.hellbender.cmdline.CommandLineProgram";
            let mut sites = vec![
                Site::new(CompareIntervalLists::OWNER, "doWork", "CompareIntervalLists.java", 46),
                Site::new(PROGRAM, "runTool", "CommandLineProgram.java", 150),
                Site::new(PROGRAM, "instanceMainPostParseArgs", "CommandLineProgram.java", 203),
            ];
            sites.extend(program::commandLineCallerSites());
            if crate::annotation_trace::vm_option(env, "StackTraceInThrowable")? == "false" {
                sites.clear();
            } else if let Ok(limit) = crate::annotation_trace::vm_option(env, "MaxJavaStackTraceDepth")?.parse::<usize>() {
                if limit > 0 {
                    sites.truncate(limit);
                }
            }
            return Err(failure.with_java_trace(
                "org.broadinstitute.hellbender.exceptions.UserException", &sites,
            ));
        }
        println!("Intervals are equal");
        Ok(())
    }

    #[derive(Default)]
    struct CompareIntervalLists {
        first: Option<String>,
        second: Option<String>,
        reference: Option<String>,
    }

    impl ScalarCommand for CompareIntervalLists {
        const EXPERIMENTAL: bool = false;
        const TOOL: &'static str = "CompareIntervalLists";
        const OWNER: &'static str = "org.broadinstitute.hellbender.tools.CompareIntervalLists";
        const SUMMARY: &'static str = "Compare two interval lists to see if they are equal";
        const FIELDS: &'static [Argument] = &[
            Argument {
                name: "L",
                short: "",
                kind: "String",
                cardinality: Cardinality::Required,
                doc: "Undocumented option",
            },
            Argument {
                name: "L2",
                short: "",
                kind: "String",
                cardinality: Cardinality::Required,
                doc: "Undocumented option",
            },
            crate::required_reference_input_argument_collection::referenceInputPathSpecifier,
            program::GATK_CONFIG_FILE,
            program::VERBOSITY,
            program::NIO_PROJECT_FOR_REQUESTER_PAYS,
            program::NIO_MAX_REOPENS,
            program::QUIET,
            program::tmpDir,
            program::useJdkDeflater,
            program::useJdkInflater,
        ];

        fn bind(&mut self, _: &mut JNIEnv, field: &Argument, value: Option<String>) -> HtsResult<()> {
            match field.name {
                "L" => self.first = value,
                "L2" => self.second = value,
                "reference" => self.reference = value,
                _ => unreachable!("unexpected CompareIntervalLists argument"),
            }
            Ok(())
        }

        fn validate(&self) -> HtsResult<()> {
            for (name, value) in [("L", &self.first), ("L2", &self.second), ("reference", &self.reference)] {
                if value.is_none() {
                    return Err(program::ArgumentExceptionSite::Missing.error(Failure(
                        1, format!("Argument {name} was missing: Argument '{name}' is required"),
                    )));
                }
            }
            Ok(())
        }

        fn execute(&mut self, env: &mut JNIEnv) -> HtsResult<Option<i32>> {
            program::toolInfo(env, Self::OWNER, "Initializing engine")?;
            program::toolInfo(env, Self::OWNER, "Done initializing engine")?;
            let result = doWork(
                env,
                self.reference.as_deref().expect("validated reference"),
                self.first.as_deref().expect("validated L"),
                self.second.as_deref().expect("validated L2"),
            ).map_err(|e| pending(env, e));
            let shutdown = program::toolInfo(env, Self::OWNER, "Shutting down engine");
            result.and(shutdown)?;
            Ok(Some(0))
        }
    }

    pub fn run_worker(env: &mut JNIEnv, args: &[String]) -> ExitCode {
        let raw = args.iter().map(std::ffi::OsString::from).collect::<Vec<_>>();
        program::runScalarCommand::<CompareIntervalLists>(env, &raw)
    }
}
#[cfg(feature = "htsjdk-jni")]
pub use native::run_worker;
