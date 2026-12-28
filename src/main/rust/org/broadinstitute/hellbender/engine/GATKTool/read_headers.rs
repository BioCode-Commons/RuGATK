//! GATKTool read startup for header-only commands. Merging, interval
//! validation and dictionary checks precede the tool-specific callback.
#![allow(non_snake_case)]
use crate::{
    failure::{Failure, HtsResult},
    gatk_tool_native::{createHeaderMerger, initialize_reference, load_master_for_reads, InputHeaders},
    main_program::ToolUsage,
    queryname_sam::scalarGATKPath,
    read_walker_native::ARGS,
    required_interval_argument_collection::ReadIntervalOptions,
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
    raw: Option<&'a str>,
    tag: Option<&'a str>,
}

impl HeaderOutput<'_> {
    pub(crate) fn getOutputStream(&self, field: &str) -> HtsResult<Box<dyn Write + Send>> {
        let raw = self.raw.ok_or_else(|| runtime(format!(
            r#"java.lang.NullPointerException: Cannot invoke "org.broadinstitute.hellbender.engine.GATKPath.getOutputStream()" because "this.{field}" is null"#
        )))?;
        let path = HtsPath::new(raw).map_err(user_error)?;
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
        out.write_str(self.raw.unwrap_or("null"))?;
        if let Some(tag) = self.tag { write!(out, ":{tag}")?; }
        Ok(())
    }
}

pub(crate) struct HeaderCommand {
    pub(crate) usage: ToolUsage,
    pub(crate) requiresReads: bool,
    pub(crate) extra: &'static [ArgumentSpec<'static>],
    pub(crate) apply: fn(&SAMFileHeader, HeaderOutput<'_>, &ParsedArguments<'_>) -> HtsResult<()>,
}

fn run(args: &ParsedArguments<'_>, command: &HeaderCommand) -> HtsResult<()> {
    let usage = command.usage;
    let output = HeaderOutput {
        raw: scalarGATKPath(args, "output"),
        tag: args.tags("output").first().and_then(Option::as_deref),
    };
    let policy = match args.get("read-validation-stringency").unwrap_or("SILENT") {
        "SILENT" => Some(ValidationStringency::SILENT),
        "LENIENT" => Some(ValidationStringency::LENIENT),
        "STRICT" => Some(ValidationStringency::STRICT),
        "null" => None,
        raw => {
            usage.print_parse_error_usage();
            return Err(Failure(1, format!(
                "Argument read-validation-stringency has a bad value: {raw}. '{raw}' is not a valid value for ValidationStringency. Allowed values are Possible values: {{STRICT, LENIENT, SILENT}} "
            )));
        }
    };
    let options = ReadIntervalOptions::bind(args)
        .inspect_err(|_| usage.print_parse_error_usage())?;
    let reference = scalarGATKPath(args, "reference")
        .map(HtsPath::new)
        .transpose()
        .map_err(user_error)?;
    // Check the temp directory before opening a reference or any read input.
    crate::command_line_program_native::checkedReadToolTempPath(
        scalarGATKPath(args, "tmp-dir"),
        usage,
        args.get("verbosity"),
    )?;
    let master = load_master_for_reads(args)?;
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
    factory.setValidationStringency(policy.ok_or_else(|| runtime(
        "java.lang.IllegalArgumentException: null validationStringency not allowed"
    ))?);
    if let Some(reference) = ref_path {
        factory.referenceSequence(reference).map_err(user_error)?;
    } else if has_cram {
        return Err(user_error("A reference file is required when using CRAM files.  A reference is specified with the -R command line argument."));
    }
    let bounded = !args.values("intervals").is_empty() || !args.values("exclude-intervals").is_empty();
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
    (command.apply)(header, output, args)
}

impl HeaderCommand {
    pub(crate) fn execute(&self, args: &[String]) -> HtsResult<()> {
        let usage = self.usage;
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
        // Barclay visits the command's output field before the inherited
        // read arguments. This decides which absent requirement is reported.
        if let Some(output) = specs.iter().position(|s| s.name == "output") {
            specs[..=output].rotate_right(1);
        }
        for spec in &mut specs {
            match spec.name {
                "input" => {
                    spec.required = self.requiresReads;
                    spec.taggable = true;
                }
                "output" => {
                    spec.required = true;
                    spec.taggable = true;
                }
                "read-index" | "reference" | "tmp-dir" => spec.taggable = true,
                _ => {}
            }
        }
        // The two commands read only the header and write uncompressed text.
        // They inherit the compression switches without creating a BGZF writer.
        specs.extend([
            ArgumentSpec::new("sequence-dictionary", "", false, false).taggable(),
            ArgumentSpec::new("use-jdk-deflater", "jdk-deflater", true, false),
            ArgumentSpec::new("use-jdk-inflater", "jdk-inflater", true, false),
        ]);
        specs.extend_from_slice(self.extra);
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
        // Scope the log level through startup. Only a conversion failure
        // here is a parse error; startup errors retain their own diagnostics.
        crate::command_line_program_native::withVerbosity(
            parsed.get("verbosity"), || Ok(run(&parsed, self)),
        ).inspect_err(|_| usage.print_parse_error_usage())?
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
