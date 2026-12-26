//! CountBasesInReference.apply and onTraversalSuccess.
#[cfg(not(feature = "jvm-free"))]
use std::process::ExitCode;

#[cfg(feature = "jvm-free")]
#[path = "CountBasesInReference/native.rs"]
mod jvm_free;
#[cfg(feature = "jvm-free")]
pub use jvm_free::{run, run_cli, run_os};

#[cfg(not(feature = "jvm-free"))]
fn launch(args: &[String]) -> Result<std::process::ExitStatus, String> {
    crate::htsjdk_io::reference_reader_command()?
        .arg("CountBasesInReference")
        .args(args)
        .status()
        .map_err(|e| format!("Cannot start the reference worker: {e}"))
}

#[cfg(not(feature = "jvm-free"))]
pub fn run(args: &[String]) -> Result<(), String> {
    let status = launch(args)?;
    if status.success() {
        Ok(())
    } else {
        Err(format!("CountBasesInReference exited with {status}"))
    }
}

#[cfg(not(feature = "jvm-free"))]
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

#[cfg(any(feature = "jvm-free", feature = "htsjdk-jni"))]
#[allow(non_snake_case)]
struct CountBasesInReference<'a> {
    baseCounts: [i64; 256],
    output: Option<&'a str>,
}

#[cfg(any(feature = "jvm-free", feature = "htsjdk-jni"))]
impl CountBasesInReference<'_> {
    fn apply(&mut self, bases: &[u8]) -> crate::failure::HtsResult<()> {
        for &base in bases {
            if base > 127 {
                return Err(crate::failure::Failure(
                    3,
                    "reference base exceeds signed array index".into(),
                ));
            }
            let n = &mut self.baseCounts[usize::from(base)];
            *n = n.wrapping_add(1);
        }
        Ok(())
    }

    fn counts_text(&self) -> String {
        use std::fmt::Write;
        let mut text = String::new();
        for (i, &n) in self.baseCounts.iter().enumerate() {
            if n > 0 {
                writeln!(text, "{} : {n}", char::from(i as u8)).expect("writing to String");
            }
        }
        text
    }
}

#[cfg(feature = "htsjdk-jni")]
mod native {
    use super::CountBasesInReference;
    use crate::{
        command_line_program::{self as program, Argument, Cardinality},
        optional_text_output,
        reference_input_argument_collection::ReferenceInputArgumentCollection,
        reference_types::{Failure, HtsResult},
        reference_walker,
    };
    use jni::JNIEnv;
    use std::process::ExitCode;

    impl reference_walker::ReferenceWalker for CountBasesInReference<'_> {
        fn apply(&mut self, bases: &[u8]) -> HtsResult<()> {
            CountBasesInReference::apply(self, bases)
        }

        #[allow(non_snake_case)]
        fn onTraversalSuccess(&self, env: &mut JNIEnv) -> HtsResult<()> {
            let text = self.counts_text();
            optional_text_output::print(env, self.output, &text)?;
            print!("{text}");
            Ok(())
        }
    }
    const TOOL: &str = "CountBasesInReference";
    const OWNER: &str = "org.broadinstitute.hellbender.tools.walkers.fasta.CountBasesInReference";
    const SUMMARY:&str="Count the number of times each individual base occurs in a reference file and print to standard output (and optionally to a file).";
    const INPUT: Argument = Argument {
        name: "input",
        short: "I",
        kind: "GATKPath",
        cardinality: Cardinality::ManyOptional,
        doc: "BAM/SAM/CRAM file containing reads",
    };
    const OUTPUT: Argument = Argument {
        name: "output",
        short: "O",
        kind: "GATKPath",
        cardinality: Cardinality::Optional,
        doc: "Optional output file",
    };
    #[allow(non_snake_case)]
    fn instanceMain(env: &mut JNIEnv, raw: Vec<String>, embedded: bool) -> HtsResult<()> {
        let config = crate::config_factory::initializeConfigurationsFromCommandLineArgs(env, &raw)?;
        if raw
            .iter()
            .any(|a| matches!(a.as_str(), "--version" | "-version"))
        {
            crate::main_program::print_version_to_system_out(env)?;
            return Ok(());
        }
        if embedded && !crate::main_program::discoverProgramPackage(env)? {
            return crate::main_program::unknownCommandInEmptyPackage(env, TOOL);
        }
        crate::logging_utils::initialize(env)?;
        crate::read_walker::filter_options::header::checkPluginConstructors(
            config.read_filter_packages(),
        )?;
        let discovered = config.discoveredReadFilters();
        let fields = crate::gatk_tool::cli::ARGUMENTS
            .iter()
            .map(|f| match f.name {
                "reference" => {
                    crate::required_reference_input_argument_collection::referenceInputPathSpecifier
                }
                "input" => INPUT,
                "output" => OUTPUT,
                _ => *f,
            })
            .filter(|f| match f.cardinality {
                Cardinality::ReadFilter(m) => m.owner.is_none_or(|name| discovered.contains(&name)),
                _ => true,
            })
            .collect::<Vec<_>>();
        let mut enabled = None;
        let opts = match program::parseDecodedArgs(env, &fields, raw) {
            Ok(program::ParsedArguments::Help) => {
                eprint!(
                    "{}",
                    program::getUsage(env, TOOL, SUMMARY, &config, &fields, None)?
                );
                println!("Tool returned:\n0");
                return Ok(());
            }
            Ok(program::ParsedArguments::Version) => {
                eprintln!("Version:{}", crate::runtime_utils::getVersion(env)?);
                println!("Tool returned:\n0");
                return Ok(());
            }
            Ok(program::ParsedArguments::Values(values, tags)) => {
                crate::gatk_tool::cli::Options::parse(
                    env,
                    &fields,
                    &config,
                    None,
                    values,
                    tags,
                    &mut enabled,
                )
                .and_then(|o| {
                    if o.referenceArguments.getReferenceSpecifier().is_none() {
                        Err(program::ArgumentExceptionSite::Missing.error(Failure(
                            1,
                            "Argument reference was missing: Argument 'reference' is required"
                                .into(),
                        )))
                    } else {
                        Ok(o)
                    }
                })
            }
            Err(e) => Err(e),
        };
        let opts = match opts {
            Err(e) if e.0 == 1 => {
                eprintln!(
                    "{}",
                    program::getUsage(env, TOOL, SUMMARY, &config, &fields, enabled.as_deref())?
                );
                return Err(e);
            }
            other => other?,
        };
        let run = program::runConfiguredTool(env, OWNER, &config, &opts, |env| {
            let mut tool = CountBasesInReference {
                baseCounts: [0; 256],
                output: opts.output.as_deref(),
            };
            let result = reference_walker::run(env, OWNER, &opts, &mut tool);
            let shutdown = program::toolInfo(env, OWNER, "Shutting down engine");
            result.and(shutdown)
        });
        if let Err(failure) = run {
            if failure.0 == 1 {
                eprintln!(
                    "{}",
                    program::getUsage(env, TOOL, SUMMARY, &config, &fields, enabled.as_deref())?
                );
            }
            return Err(failure);
        }
        println!("Tool returned:\n0");
        Ok(())
    }
    pub fn run_worker(env: &mut JNIEnv, args: &[String]) -> ExitCode {
        let raw = args.iter().map(std::ffi::OsString::from).collect::<Vec<_>>();
        match program::run_command_in_jvm(env, &raw, false, instanceMain) {
            Ok(code) => code,
            Err(failure) => {
                eprintln!("{}", failure.1);
                ExitCode::from(failure.0)
            }
        }
    }

    pub fn run_os(args: &[std::ffi::OsString]) -> ExitCode {
        program::run_native_command(args, instanceMain)
    }
}

#[cfg(feature = "htsjdk-jni")]
pub use native::{run_os, run_worker};
