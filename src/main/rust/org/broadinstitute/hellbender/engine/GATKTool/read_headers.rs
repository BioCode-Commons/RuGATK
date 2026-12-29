//! GATKTool read startup for header-only commands. Merging, interval
//! validation and dictionary checks precede the tool-specific callback.
#![allow(non_snake_case)]
use crate::{
    failure::{Failure, HtsResult},
    gatk_path::GATKPath,
    gatk_tool_native::{createHeaderMerger, initialize_reference, InputHeaders},
    main_program::ToolUsage,
    read_walker_native::{bindReadPaths, sam::ReadToolOptions, ReadArguments, ARGS, SEQUENCE_DICTIONARY},
    reference_input_argument_collection::ReferenceInputArgumentCollection,
};
use ruhtsjdk::htsjdk::{
    io::IOPath,
    samtools::{
        SAMFileHeader, SAMSequenceDictionary, SAMSequenceRecord, SamFiles,
        SamReader, SamReaderFactory, SamReaderFactoryOption,
    },
};
use rupicard_barclay::argparser::command_line_argument_parser::{
    ArgumentSpec, CommandLineArgumentParser, ParsedArguments,
};
use std::{ffi::OsString, fmt::{self, Display}, io::Write, process::ExitCode};

fn user_error(reason: impl Display) -> Failure {
    Failure(2, reason.to_string())
}
fn runtime(reason: impl Display) -> Failure {
    Failure(3, reason.to_string())
}

/// Barclay treats an untagged scalar "null" as an explicitly set null
/// object. Defer dereferencing the output until the command starts writing.
pub(crate) struct HeaderOutput<'a> {
    path: Option<crate::gatk_path::GATKPath<'a>>,
}

impl HeaderOutput<'_> {
    pub(crate) fn getOutputStream(&self, field: &str) -> HtsResult<Box<dyn Write + Send>> {
        let spec = self.path.as_ref().ok_or_else(|| runtime(format!(
            r#"java.lang.NullPointerException: Cannot invoke "org.broadinstitute.hellbender.engine.GATKPath.getOutputStream()" because "this.{field}" is null"#
        )))?;
        let path = spec.asHtsPath();
        // GATKPath.getOutputStream checks isPath before the provider opens
        // the file. A failed conversion is a user error, while an open error
        // still carries the original runtime exception and nested NIO cause.
        if !path.isPath() {
            return Err(user_error(path.getToPathFailureReason()));
        }
        path.getOutputStream().map_err(|e| {
            use std::{error::Error, io::{Error as IoError, ErrorKind}};

            let mut message = format!("{}: {}", e.className(), e.getMessage());
            // The wrapper names the user's input and URI. The nested NIO
            // exception names the provider path that actually failed to open.
            // Reuse that failure, since the path may have changed since open.
            if let Some(cause) = e.source().and_then(|err| err.downcast_ref::<IoError>()) {
                let (class, reason) = match cause.kind() {
                    ErrorKind::IsADirectory => ("FileSystemException", ": Is a directory"),
                    ErrorKind::NotADirectory => ("FileSystemException", ": Not a directory"),
                    ErrorKind::NotFound => ("NoSuchFileException", ""),
                    ErrorKind::PermissionDenied => ("AccessDeniedException", ""),
                    _ => return Failure(3, message),
                };
                if let Ok(target) = path.toPath() {
                    message.push_str("\nCaused by: java.nio.file.");
                    message.push_str(class);
                    message.push_str(": ");
                    message.push_str(&target.to_string_lossy());
                    message.push_str(reason);
                }
            }
            Failure(3, message)
        })
    }
}

impl Display for HeaderOutput<'_> {
    fn fmt(&self, out: &mut fmt::Formatter<'_>) -> fmt::Result {
        match &self.path {
            Some(path) => Display::fmt(path, out),
            None => out.write_str("null"),
        }
    }
}

pub(crate) struct HeaderCommand {
    pub(crate) usage: ToolUsage,
    pub(crate) requiresReads: bool,
    pub(crate) extra: &'static [ArgumentSpec<'static>],
    pub(crate) apply: fn(&SAMFileHeader, HeaderOutput<'_>, &ParsedArguments<'_>) -> HtsResult<()>,
}

fn run(args: &ParsedArguments<'_>, command: &HeaderCommand) -> HtsResult<()> {
    use crate::read_walker_native::{filter_options::native::validateWalkerPlugins, library};
    let usage = command.usage;
    let arguments = bindReadPaths(args, || {
        let path = GATKPath::fromArguments(args, "output")?;
        Ok(HeaderOutput { path })
    }).inspect_err(|_| usage.print_parse_error_usage())?;
    // GATKTool registers the read filter descriptor for both commands.
    // Neither traversal calls makeReadFilter: bind and resolve arguments,
    // but do not set headers on delegates or consume any records.
    let filters = library::has_header_arguments(args);
    if filters {
        library::validate_bound_header_arguments(args)
            .and_then(|_| validateWalkerPlugins(args, &["WellformedReadFilter"], true))
            .inspect_err(|_| usage.print_parse_error_usage())?;
    }
    if !args.has("output") || (command.requiresReads && arguments.reads.sources.is_empty()) {
        let name = if args.has("output") { "input" } else { "output" };
        let error = Failure(1, format!("Argument {name} was missing: Argument '{name}' is required"));
        usage.print_read_interval_error_usage(args, &error);
        return Err(error);
    }
    if filters {
        library::check_header_arguments(args)
            .inspect_err(|err| usage.print_read_interval_error_usage(args, err))?;
    }
    let tool = match usage {
        ToolUsage::GetSampleName => "GetSampleName",
        ToolUsage::PrintReadsHeader => "PrintReadsHeader",
        _ => unreachable!(),
    };
    arguments.start(tool, |bound, _| start(args, command, bound))
}

fn start(
    args: &ParsedArguments<'_>,
    command: &HeaderCommand,
    arguments: ReadArguments<'_, HeaderOutput<'_>>,
) -> HtsResult<()> {
    let usage = command.usage;
    let ReadArguments {
        reads: bound, reference, master, output, intervals: options, policy, seconds, ..
    } = arguments;
    let master = master.as_ref().map(crate::reference_utils_native::loadFastaDictionaryPath).transpose()?;
    let ref_path = reference.getReferencePath()?;
    let ref_dict = ref_path.map(initialize_reference).transpose()?;
    let has_cram = bound.sources.iter().any(IOPath::isCram);
    let mut factory = SamReaderFactory::makeDefault();
    if let Some(reference) = ref_path {
        factory.referenceSequence(reference).map_err(user_error)?;
    } else if has_cram {
        return Err(user_error("A reference file is required when using CRAM files.  A reference is specified with the -R command line argument."));
    }
    let bounded = !args.values("intervals").is_empty() || !args.values("exclude-intervals").is_empty();
    if bounded && args.get("disable-bam-index-caching") != Some("true") {
        factory.enable([SamReaderFactoryOption::CACHE_FILE_BASED_INDEXES]);
    }
    // Resolve both collections before opening a file. An invalid URI takes
    // precedence over an index count mismatch or an unreadable file.
    let paths = bound.sources.iter()
        .map(|resource| resource.toPath().map_err(crate::gatk_path::inputPathFailure))
        .collect::<HtsResult<Vec<_>>>()?;
    let indices = bound.index_sources.iter()
        .map(|resource| resource.toPath().map_err(crate::gatk_path::inputPathFailure))
        .collect::<HtsResult<Vec<_>>>()?;
    let index_count = indices.len();
    if index_count != 0 && paths.len() != index_count {
        return Err(user_error(format!(
            "Must have the same number of BAM/CRAM/SAM paths and indices. Saw {} BAM/CRAM/SAMs but {} indices",
            paths.len(), index_count
        )));
    }
    let mut headers = Vec::with_capacity(paths.len());
    let mut indices = indices.into_iter();
    for (source, path) in bound.sources.iter().zip(paths) {
        crate::indexed_bam_source::require_readable(path)?;
        // The header codec sees an explicitly cleared policy only after
        // path resolution, index-count checks and format detection.
        let mut reader = if let Some(index) = indices.next() {
            crate::read_walker_native::openExplicitIndex(&factory, source, path, index, policy)?
        } else {
            let discovered = if crate::logging_utils::warnEnabled() {
                SamFiles::findIndex(path)
            } else {
                SamFiles::findIndexWithWarning(path, |_| {})
            };
            factory
                .openLocalPathWithValidationStringency(path, discovered.as_deref(), policy)
                .map_err(|err| {
                    if policy.is_none() {
                        runtime(format!("{}: {err}", err.className()))
                    } else {
                        runtime(err)
                    }
                })?
        };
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
        let best = if let Some(master) = &master {
            master
        } else if let Some(reference) = &ref_dict {
            for (name, length) in reference {
                dict.addSequence(SAMSequenceRecord::new(name, *length).map_err(user_error)?)
                    .map_err(user_error)?;
            }
            &dict
        } else {
            header.getSequenceDictionary()
        };
        options.resolve(args, best)
            .inspect_err(|err| usage.print_read_interval_error_usage(args, err))?;
    }
    if (master.is_some() || ref_dict.is_some())
        && args.get("disable-sequence-dictionary-validation") != Some("true")
    {
        InputHeaders::validate_read_headers(
            master.as_ref(), ref_dict, header.getSequenceDictionary(), has_cram,
        )?;
    }
    use crate::progress_meter::ProgressMeter;
    if !crate::command_line_program_native::infoEnabled() {
        ProgressMeter::validateSeconds(seconds)?;
        return (command.apply)(header, output, args);
    }
    // GetSampleName writes in onTraversalStart. PrintReadsHeader writes
    // during traversal. Neither command iterates records.
    let mut meter = ProgressMeter::new(seconds)?;
    if matches!(usage, ToolUsage::GetSampleName) {
        (command.apply)(header, output, args)?;
        meter.start()?;
    } else {
        meter.start()?;
        (command.apply)(header, output, args)?;
    }
    meter.stop()
}

impl HeaderCommand {
    pub(crate) fn execute(&self, args: &[String]) -> HtsResult<()> {
        let usage = self.usage;
        let _config = crate::config_factory_native::initializeReadConfigurations(args)?;
        let mut specs = ARGS.to_vec();
        for spec in &mut specs {
            ReadToolOptions::preserve_flag_alias(spec);
            match spec.name {
                "input" | "output" => {
                    // Bind path collections before reporting missing fields.
                    // run checks the declared output before inherited inputs.
                    spec.required = false;
                    spec.taggable = true;
                }
                "read-index" | "reference" | "tmp-dir" => spec.taggable = true,
                _ => {}
            }
        }
        // The two commands read only the header and write uncompressed text.
        // They inherit the compression switches without creating a BGZF writer.
        specs.extend([
            ArgumentSpec::new("help", "h", true, true),
            SEQUENCE_DICTIONARY,
            ArgumentSpec::new(crate::config_factory_native::GATK_CONFIG_FILE_OPTION, "", false, false),
        ]);
        ReadToolOptions::extend_inherited(&mut specs);
        specs.extend_from_slice(ReadToolOptions::WRITER_ARGUMENTS);
        specs.extend_from_slice(self.extra);
        specs.extend(crate::read_walker_native::library::ARGUMENTS.iter().map(|(spec, _)| *spec));
        if let Some(names) = crate::config_factory_native::restrictedReadFilters() {
            specs.retain(|spec| crate::read_walker_native::filter_options::native::isAvailable(&names, spec.name));
        }
        let parsed = CommandLineArgumentParser::new(&specs)
            .parseArguments(args)
            .map_err(|e| {
                usage.print_header_argument_error_usage(e.class_name);
                Failure(1, e.to_string())
            })?;
        // A request from an arguments file can also leave the command partially bound.
        if usage.handle_special_arguments(&parsed)? {
            return Ok(());
        }
        run(&parsed, self)
    }

    pub(crate) fn run_os(&self, argv: &[OsString]) -> ExitCode {
        let args = argv.iter().map(|s| {
            s.to_str().map(str::to_owned).ok_or_else(|| user_error("Non-UTF-8 argument"))
        }).collect::<HtsResult<Vec<_>>>();
        match args.and_then(|tokens| self.execute(&tokens)) {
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
}
