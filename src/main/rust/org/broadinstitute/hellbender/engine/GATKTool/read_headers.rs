//! GATKTool read startup for header-only commands. Merging, interval
//! validation and dictionary checks precede the tool-specific callback.
#![allow(non_snake_case)]
use crate::{
    failure::{Failure, HtsResult},
    gatk_tool_native::{createHeaderMerger, initialize_reference, sequences},
    main_program::ToolUsage,
    optional_reference_input_argument_collection_native::{
        referenceInputPathSpecifier, OptionalReferenceInputArgumentCollection,
    },
    queryname_sam::scalarGATKPath,
    read_input_argument_collection_native::{self as read_args, ReadInputArgumentCollection},
    read_walker_native::{assertReadable, setReadTraversalBounds, ARGS},
    reference_input_argument_collection_native::ReferenceInputArgumentCollection,
    required_read_input_argument_collection_native::{readFilesNames, RequiredReadInputArgumentCollection},
    sequence_dictionary_utils::validateDictionaries,
};
use ruhtsjdk::htsjdk::{
    io::{HtsPath, IOPath},
    samtools::{
        SAMFileHeader, SAMSequenceDictionary, SAMSequenceRecord, SamInputResource,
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
    raw: Option<&'a str>,
    tag: Option<&'a str>,
}

impl HeaderOutput<'_> {
    pub(crate) fn getOutputStream(&self, field: &str) -> HtsResult<Box<dyn Write + Send>> {
        let raw = self.raw.ok_or_else(|| runtime(format!(
            r#"java.lang.NullPointerException: Cannot invoke "org.broadinstitute.hellbender.engine.GATKPath.getOutputStream()" because "this.{field}" is null"#
        )))?;
        let path = HtsPath::new(raw).map_err(user_error)?;
        path.getOutputStream().map_err(|e| runtime(format!("{}: {}", e.className(), e.getMessage())))
    }
}

impl Display for HeaderOutput<'_> {
    fn fmt(&self, out: &mut fmt::Formatter<'_>) -> fmt::Result {
        out.write_str(self.raw.unwrap_or("null"))?;
        if let Some(tag) = self.tag { write!(out, ":{tag}")?; }
        Ok(())
    }
}

type HeaderAction = fn(&SAMFileHeader, &HeaderOutput<'_>, &ParsedArguments<'_>) -> HtsResult<()>;

fn run(args: &ParsedArguments<'_>, action: HeaderAction) -> HtsResult<()> {
    if !args.has("output") {
        return Err(Failure(1, "Argument output was missing: Argument 'output' is required".into()));
    }
    let output = HeaderOutput {
        raw: scalarGATKPath(args, "output"),
        tag: args.tags("output").first().and_then(Option::as_deref),
    };
    let reads = RequiredReadInputArgumentCollection::new(args)?;
    let reference = OptionalReferenceInputArgumentCollection::new(args)?;
    // CommandLineProgram checks the temp directory after binding arguments
    // and before GATKTool opens the reference or any input files.
    crate::command_line_program_native::checkTempDir(scalarGATKPath(args, "tmp-dir"))?;
    let ref_path = reference.getReferencePath()?;
    let ref_dict = ref_path.map(initialize_reference).transpose()?;
    let has_cram = reads.getReadPathSpecifiers().iter().any(|input| input.path.isCram());
    let mut factory = SamReaderFactory::makeDefault();
    let stringency = reads.getReadValidationStringency();
    if let Some(mode) = stringency {
        factory.setValidationStringency(mode);
    }
    if let Some(reference) = ref_path {
        factory.referenceSequence(reference).map_err(user_error)?;
    } else if has_cram {
        return Err(user_error("A reference file is required when using CRAM files.  A reference is specified with the -R command line argument."));
    }
    let bounded = !args.values("intervals").is_empty() || !args.values("exclude-intervals").is_empty();
    if bounded && args.get("disable-bam-index-caching") != Some("true") {
        factory.enable([SamReaderFactoryOption::CACHE_FILE_BASED_INDEXES]);
    }
    // GATKTool converts all read specifiers and then all index specifiers
    // before ReadsPathDataSource checks the counts or opens the first file.
    let paths = reads.getReadPaths()?;
    let indices = reads.getReadIndexPaths()?.unwrap_or_default();
    if !indices.is_empty() && paths.len() != indices.len() {
        return Err(user_error(format!(
            "Must have the same number of BAM/CRAM/SAM paths and indices. Saw {} BAM/CRAM/SAMs but {} indices",
            paths.len(), indices.len()
        )));
    }
    let mut headers = Vec::with_capacity(paths.len());
    for (i, path) in paths.into_iter().enumerate() {
        assertReadable(path)?;
        // Keep a cleared policy distinct from the default. As in ReadWalker,
        // an unreadable input fails before a null policy reaches the decoder.
        if stringency.is_none() {
            return Err(runtime("java.lang.IllegalArgumentException: null validationStringency not allowed"));
        }
        let mut reader = if let Some(&index) = indices.get(i) {
            let mut source = SamInputResource::ofPath(path);
            source.indexPath(index);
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
    action(header, &output, args)
}

pub(crate) fn execute(
    args: &[String],
    usage: ToolUsage,
    extra: &[ArgumentSpec<'static>],
    action: HeaderAction,
) -> HtsResult<()> {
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
            "input" => *spec = readFilesNames,
            "read-index" => *spec = read_args::readIndices,
            "read-validation-stringency" => *spec = read_args::readValidationStringency,
            "reference" => *spec = referenceInputPathSpecifier,
            "tmp-dir" => spec.taggable = true,
            "output" => {
                spec.taggable = true;
                spec.required = true;
            }
            _ => {}
        }
    }
    specs.extend_from_slice(extra);
    let parsed = CommandLineArgumentParser::new(&specs)
        .parseArguments(args)
        .map_err(|e| Failure(1, e.to_string()))?;
    // Barclay can return a partially bound command for a help request,
    // including one discovered while expanding an arguments file.
    if usage.handle_special_arguments(&parsed)? {
        return Ok(());
    }
    run(&parsed, action)
}

pub(crate) fn run_os(
    argv: &[OsString],
    usage: ToolUsage,
    extra: &[ArgumentSpec<'static>],
    action: HeaderAction,
) -> ExitCode {
    let from_os = || -> HtsResult<()> {
        let args = argv
            .iter()
            .map(|s| {
                s.to_str()
                    .map(str::to_owned)
                    .ok_or_else(|| user_error("Non-UTF-8 argument"))
            })
            .collect::<HtsResult<Vec<_>>>()?;
        execute(&args, usage, extra, action)
    };
    match from_os() {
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
