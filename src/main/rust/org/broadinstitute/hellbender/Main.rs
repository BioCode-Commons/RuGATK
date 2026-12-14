//! Native tool dispatch, corresponding to Main.java in GATK 4.7.0.0.
use std::{env, process::ExitCode};

use crate::{count_variants, variants_to_table};

/// Version fields from the checksum-locked GATK 4.7.0.0 release manifest.
#[allow(non_snake_case)]
fn printVersionInfo() {
    println!(
        "The Genome Analysis Toolkit (GATK) v4.7.0.0\nHTSJDK Version: 5.0.0\nPicard Version: 3.5.0"
    );
}

#[allow(non_snake_case)]
pub fn mainEntry() -> ExitCode {
    let argv: Vec<_> = env::args_os().skip(1).collect();
    let (tool, args) = match argv.split_first() {
        Some(parts) => parts,
        None => {
            eprintln!("Usage: gatk-rs <tool> [arguments]\nUse --list to see native tools.");
            return ExitCode::FAILURE;
        }
    };
    let Some(tool) = tool.to_str() else {
        eprintln!("Unknown native tool");
        return ExitCode::FAILURE;
    };
    #[cfg(feature = "htsjdk-jni")]
    if tool == "PrintBGZFBlockInformation" {
        return crate::print_bgzf_block_information::run_os(args);
    }
    #[cfg(feature = "htsjdk-jni")]
    if tool == "CheckReferenceCompatibility" {
        return crate::check_reference_compatibility::run_os(args);
    }
    #[cfg(feature = "htsjdk-jni")]
    if tool == "GatherPileupSummaries" {
        return crate::gather_pileup_summaries::run_os(args);
    }
    #[cfg(feature = "htsjdk-jni")]
    if tool == "CountBasesInReference" {
        return crate::count_bases_in_reference::run_os(args);
    }
    #[cfg(feature = "htsjdk-jni")]
    if tool == "ShiftFasta" {
        return crate::shift_fasta::run_os(args);
    }
    #[cfg(feature = "htsjdk-jni")]
    if matches!(
        tool,
        "PrintReadsHeader"
            | "CountReads"
            | "CountBases"
    ) {
        let class = "org.broadinstitute.hellbender.Main";
        let _calls = crate::java_stack_trace::CallerScope::enter(&[
            crate::java_stack_trace::Site::new(class, "main", "Main.java", 306),
            crate::java_stack_trace::Site::new(class, "mainEntry", "Main.java", 209),
            crate::java_stack_trace::Site::new(class, "runCommandLineProgram", "Main.java", 166),
        ]);
        return match tool {
            "CountReads" => crate::gatk_tool::cli::run_with_args(
                crate::gatk_tool::cli::ReadTool::CountReads,
                args,
            ),
            "CountBases" => crate::gatk_tool::cli::run_with_args(
                crate::gatk_tool::cli::ReadTool::CountBases,
                args,
            ),
            _ => crate::print_reads_header::run_os(args),
        };
    }
    match tool {
        "AnnotateVcfWithExpectedAlleleFraction" => return crate::annotate_vcf_with_expected_allele_fraction::run_cli_os(args),
        "RemoveNearbyIndels" => return crate::remove_nearby_indels::run_cli_os(args),
        "UpdateVCFSequenceDictionary" => return crate::update_vcf_sequence_dictionary::run_cli_os(args),
        _ => {}
    }
    if !matches!(tool, "-h" | "--help")
        && argv
            .iter()
            .any(|arg| arg == "-version" || arg == "--version")
    {
        printVersionInfo();
        return ExitCode::SUCCESS;
    }
    match tool {
        "IndexFeatureFile" => return crate::index_feature_file::run_cli_os(args),
        "ValidateVariants" => return crate::validate_variants::run_cli_os(args),
        "CountFalsePositives" => return crate::count_false_positives::run_cli_os(args),
        "CountVariants" => return count_variants::run_cli_os(args),
        _ => {}
    }
    let args: Vec<_> = env::args().skip(2).collect();
    let args = &args[..];
    let result = match tool {
        "CompareIntervalLists" => return crate::compare_interval_lists::run_cli(args),
        "FastaReferenceMaker" => return crate::fasta_reference_maker::run_cli(args),
        "FastaAlternateReferenceMaker" => {
            return crate::fasta_alternate_reference_maker::run_cli(args)
        }
        "CountBasesInReference" => return crate::count_bases_in_reference::run_cli(args),
        "CountReads" | "CountBases" | "FlagStat" | "GetSampleName" => {
            return crate::run_read_cli(tool, args)
        }
        "VariantsToTable" => return variants_to_table::run_cli(args),
        "--list" | "--help" | "-h" if args.is_empty() => {
            println!("AnnotateVcfWithExpectedAlleleFraction\n{}CompareIntervalLists\nCountBases\nCountBasesInReference\nCountFalsePositives\nCountReads\nCountVariants\nFastaAlternateReferenceMaker\nFastaReferenceMaker\nFlagStat{}\nGetSampleName\nIndexFeatureFile{}\nRemoveNearbyIndels\nUpdateVCFSequenceDictionary\nValidateVariants\nVariantsToTable", if cfg!(feature="htsjdk-jni") {"CheckReferenceCompatibility\n"} else {""}, if cfg!(feature="htsjdk-jni") {"\nGatherPileupSummaries"} else {""}, if cfg!(feature="htsjdk-jni") {"\nPrintBGZFBlockInformation\nPrintReadsHeader\nShiftFasta"} else {""});
            Ok(())
        }
        _ if tool.starts_with('-') => {
            let message = format!("'{tool}' is not a valid command.\n");
            eprintln!("***********************************************************************\n\nA USER ERROR has occurred: {message}\n\n***********************************************************************\nSet the system property GATK_STACKTRACE_ON_USER_EXCEPTION (--java-options '-DGATK_STACKTRACE_ON_USER_EXCEPTION=true') to print the stack trace.");
            return ExitCode::from(2);
        }
        _ => Err(format!("unknown native tool or option: {tool}")),
    };
    match result {
        Ok(()) => ExitCode::SUCCESS,
        Err(message) => {
            eprintln!("{message}");
            ExitCode::FAILURE
        }
    }
}

// Main.extractCommandLineProgram asks the caller's context ClassLoader for the program packages.
// The original empty package directory is retained in the locked JAR so a host's delegation
// policy can expose or hide the native GATK namespace as it does the original Java namespace.
#[cfg(feature = "htsjdk-jni")]
#[allow(non_snake_case)]
pub(crate) fn discoverProgramPackage(
    env: &mut jni::JNIEnv,
) -> crate::reference_types::HtsResult<bool> {
    let finder = env.new_object(
        "org/broadinstitute/barclay/argparser/ClassFinder",
        "()V",
        &[],
    )?;
    let system = env
        .call_static_method(
            "java/lang/ClassLoader",
            "getSystemClassLoader",
            "()Ljava/lang/ClassLoader;",
            &[],
        )?
        .l()?;
    let name = env.new_string("picard.cmdline.CommandLineProgram")?;
    let base = env
        .call_static_method(
            "java/lang/Class",
            "forName",
            "(Ljava/lang/String;ZLjava/lang/ClassLoader;)Ljava/lang/Class;",
            &[(&name).into(), false.into(), (&system).into()],
        )?
        .l()?;
    for package in ["org.broadinstitute.hellbender", "picard"] {
        let package = env.new_string(package)?;
        env.call_method(
            &finder,
            "find",
            "(Ljava/lang/String;Ljava/lang/Class;)V",
            &[(&package).into(), (&base).into()],
        )?;
    }

    let thread = env
        .call_static_method(
            "java/lang/Thread",
            "currentThread",
            "()Ljava/lang/Thread;",
            &[],
        )?
        .l()?;
    let loader = env
        .call_method(
            thread,
            "getContextClassLoader",
            "()Ljava/lang/ClassLoader;",
            &[],
        )?
        .l()?;
    let package = env.new_string("org/broadinstitute/hellbender")?;
    let urls = env
        .call_method(
            loader,
            "getResources",
            "(Ljava/lang/String;)Ljava/util/Enumeration;",
            &[(&package).into()],
        )?
        .l()?;
    Ok(env.call_method(urls, "hasMoreElements", "()Z", &[])?.z()?)
}

#[cfg(feature = "htsjdk-jni")]
#[allow(non_snake_case)]
pub(crate) fn unknownCommandInEmptyPackage(
    env: &mut jni::JNIEnv,
    name: &str,
) -> crate::reference_types::HtsResult<()> {
    // Main.printUsage with no discovered program groups, followed by getSuggestedAlternateCommand.
    const BOLDRED: &str = "\x1b[1m\x1b[31m";
    const GREEN: &str = "\x1b[32m";
    const WHITE: &str = "\x1b[37m";
    const KNRM: &str = "\x1b[0m";
    let usage=format!("{BOLDRED}USAGE:  {GREEN}<program name>{BOLDRED} [-h]\n\n{KNRM}{BOLDRED}Available Programs:\n{KNRM}{WHITE}{}\n{KNRM}", "-".repeat(86));
    crate::command_line_program::printErrorLine(env, &usage)?;
    Err(crate::reference_types::Failure(
        2,
        format!("'{name}' is not a valid command.\n"),
    ))
}

/// Finish the top-level native executable after all command calls have returned.
/// Embedding callers retain the runtime across invocations.
///
/// # Safety
/// The calling executable must own process termination, with no live or future
/// attachments or callbacks to the shared read JVM.
#[doc(hidden)]
pub unsafe fn finish_cli(status: ExitCode) -> ExitCode {
    #[cfg(feature = "htsjdk-jni")]
    if let Err(error) = unsafe { crate::read_runtime::shutdown_cli_vm() } {
        eprintln!("{}", error.1);
        if status == ExitCode::SUCCESS {
            return ExitCode::from(error.0);
        }
    }
    status
}

#[cfg(feature = "htsjdk-jni")]
#[allow(non_snake_case)]
pub(crate) fn printStackTraceOnUserExceptions(
    env: &mut jni::JNIEnv,
) -> crate::reference_types::HtsResult<bool> {
    let key = env.new_string("GATK_STACKTRACE_ON_USER_EXCEPTION")?;
    let value = env
        .call_static_method(
            "java/lang/System",
            "getenv",
            "(Ljava/lang/String;)Ljava/lang/String;",
            &[(&key).into()],
        )?
        .l()?;
    let true_string = env.new_string("true")?;
    if env
        .call_method(
            true_string,
            "equals",
            "(Ljava/lang/Object;)Z",
            &[(&value).into()],
        )?
        .z()?
    {
        return Ok(true);
    }
    Ok(env
        .call_static_method(
            "java/lang/Boolean",
            "getBoolean",
            "(Ljava/lang/String;)Z",
            &[(&key).into()],
        )?
        .z()?)
}
