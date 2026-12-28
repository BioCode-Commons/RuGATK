//! GATKTool read startup for header-only commands. Merging, interval
//! validation and dictionary checks precede the tool-specific callback.
#![allow(non_snake_case)]
use crate::{
    failure::{Failure, HtsResult},
    gatk_tool_native::{createHeaderMerger, initialize_reference, sequences},
    main_program::ToolUsage,
    read_walker_native::{setReadTraversalBounds, ARGS},
    sequence_dictionary_utils::validateDictionaries,
};
use ruhtsjdk::htsjdk::{
    io::{HtsPath, IOPath},
    samtools::{
        util::IOUtil, SAMFileHeader, SAMSequenceDictionary, SAMSequenceRecord, SamInputResource,
        SamReader, SamReaderFactory, SamReaderFactoryOption, ValidationStringency,
    },
};
use rupicard_barclay::argparser::command_line_argument_parser::{
    ArgumentSpec, CommandLineArgumentParser, ParsedArguments,
};
use std::{ffi::OsString, fmt::Display, process::ExitCode};

fn user_error(reason: impl Display) -> Failure {
    Failure(2, reason.to_string())
}
fn runtime(reason: impl Display) -> Failure {
    Failure(3, reason.to_string())
}

type HeaderAction = fn(&SAMFileHeader, &str, &ParsedArguments<'_>) -> HtsResult<()>;

fn run(args: &ParsedArguments<'_>, action: HeaderAction) -> HtsResult<()> {
    let output = args.get("output").ok_or_else(|| {
        Failure(
            1,
            "Argument output was missing: Argument 'output' is required".into(),
        )
    })?;
    let reference = args
        .get("reference")
        .map(HtsPath::new)
        .transpose()
        .map_err(user_error)?;
    // Check the temp directory before opening a reference or any read input.
    // An untagged null clears the argument, while a tagged null is a path.
    let tmp = args.get("tmp-dir").filter(|&v| {
        v != "null" || args.tags("tmp-dir").first().is_some_and(Option::is_some)
    });
    crate::command_line_program_native::checkTempDir(tmp)?;
    let ref_path = reference
        .as_ref()
        .map(IOPath::toPath)
        .transpose()
        .map_err(user_error)?;
    let ref_dict = ref_path.map(initialize_reference).transpose()?;
    let paths = args
        .values("input")
        .iter()
        .map(|s| HtsPath::new(s).map_err(user_error))
        .collect::<HtsResult<Vec<_>>>()?;
    let indices = args.values("read-index");
    let has_cram = paths.iter().any(IOPath::isCram);
    let mut factory = SamReaderFactory::makeDefault();
    factory.setValidationStringency(
        match args.get("read-validation-stringency").unwrap_or("SILENT") {
            "SILENT" => ValidationStringency::SILENT,
            "LENIENT" => ValidationStringency::LENIENT,
            "STRICT" => ValidationStringency::STRICT,
            mode => {
                return Err(Failure(
                    1,
                    format!("Invalid read validation stringency: {mode}"),
                ))
            }
        },
    );
    if let Some(reference) = ref_path {
        factory.referenceSequence(reference).map_err(user_error)?;
    } else if has_cram {
        return Err(user_error("A reference file is required when using CRAM files.  A reference is specified with the -R command line argument."));
    }
    let bounded = args.has("intervals") || args.has("exclude-intervals");
    if bounded && args.get("disable-bam-index-caching") != Some("true") {
        factory.enable([SamReaderFactoryOption::CACHE_FILE_BASED_INDEXES]);
    }
    if !indices.is_empty() && paths.len() != indices.len() {
        return Err(user_error(format!(
            "Must have the same number of BAM/CRAM/SAM paths and indices. Saw {} BAM/CRAM/SAMs but {} indices",
            paths.len(), indices.len()
        )));
    }
    let mut headers = Vec::with_capacity(paths.len());
    for (i, resource) in paths.iter().enumerate() {
        let path = resource.toPath().map_err(user_error)?;
        IOUtil::assertFileIsReadable(path).map_err(|e| {
            user_error(format!(
                "Couldn't read file. Error was: {} with exception: {e}",
                path.display()
            ))
        })?;
        let mut reader = if let Some(index) = indices.get(i) {
            let mut source = SamInputResource::ofPath(path);
            let index = HtsPath::new(index).map_err(user_error)?;
            source.indexPath(index.toPath().map_err(user_error)?);
            factory.openResource(source)
        } else {
            factory.openPath(path)
        }
        .map_err(runtime)?;
        let header = reader.getSharedFileHeader();
        reader.close().map_err(runtime)?;
        headers.push(header.ok_or_else(|| user_error(
            "Bad input: The given input bam has no header or no read groups.  Cannot determine a sample name."
        ))?);
    }
    let merger;
    let header = if headers.len() == 1 {
        headers[0].as_ref()
    } else {
        merger = createHeaderMerger(headers)?;
        merger.getMergedHeader()
    };
    if bounded {
        let mut dict = SAMSequenceDictionary::new();
        let best = if let Some(reference) = &ref_dict {
            for (name, length) in reference {
                dict.addSequence(SAMSequenceRecord::new(name, *length).map_err(user_error)?)
                    .map_err(user_error)?;
            }
            &dict
        } else {
            header.getSequenceDictionary()
        };
        setReadTraversalBounds(args, best)?;
    }
    if let Some(reference) = &ref_dict {
        if args.get("disable-sequence-dictionary-validation") != Some("true") {
            let reads = sequences(header.getSequenceDictionary())?;
            validateDictionaries("reference", reference, "reads", &reads, has_cram)?;
        }
    }
    action(header, output, args)
}

pub(crate) fn run_os(
    argv: &[OsString],
    usage: ToolUsage,
    extra: &[ArgumentSpec<'static>],
    action: HeaderAction,
) -> ExitCode {
    let execute = || -> HtsResult<()> {
        let args = argv
            .iter()
            .map(|s| {
                s.to_str()
                    .map(str::to_owned)
                    .ok_or_else(|| user_error("Non-UTF-8 argument"))
            })
            .collect::<HtsResult<Vec<_>>>()?;
        let mut specs = ARGS
            .iter()
            .copied()
            .filter(|s| {
                !matches!(
                    s.name,
                    "read-filter"
                        | "inverted-read-filter"
                        | "disable-read-filter"
                        | "disable-tool-default-read-filters"
                        | "minimum-mapping-quality"
                        | "maximum-mapping-quality"
                )
            })
            .collect::<Vec<_>>();
        for spec in &mut specs {
            match spec.name {
                "output" => spec.required = true,
                "tmp-dir" => spec.taggable = true,
                _ => {}
            }
        }
        specs.extend_from_slice(extra);
        let parsed = CommandLineArgumentParser::new(&specs)
            .parseArguments(&args)
            .map_err(|e| Failure(1, e.to_string()))?;
        // A request from an arguments file can also leave the command partially bound.
        if usage.handle_special_arguments(&parsed)? {
            return Ok(());
        }
        run(&parsed, action)
    };
    match execute() {
        Ok(()) => ExitCode::SUCCESS,
        Err(error) => {
            if matches!(error.0, 1 | 2) {
                eprintln!("***********************************************************************\n\nA USER ERROR has occurred: {error}\n\n***********************************************************************\nSet the system property GATK_STACKTRACE_ON_USER_EXCEPTION (--java-options '-DGATK_STACKTRACE_ON_USER_EXCEPTION=true') to print the stack trace.");
            } else {
                eprintln!("{error}");
            }
            ExitCode::from(error.0)
        }
    }
}
