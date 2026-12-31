//! Read examples share the standard ReadWalker filters, interval traversal and text output.
use crate::{
    failure::{Failure, HtsResult},
    gatk_path::GATKPath,
    main_program::ToolUsage,
    queryname_sam::run_cli_with_usage,
    read_constants::{NULL_SEQUENCE_STRING, UNSET_POSITION},
    read_walker_context::ReadReferenceContext,
    read_walker_native::{
        library, mapped,
        sam::{sam_specs, ReadToolOptions, ReadTraversal},
        SEQUENCE_DICTIONARY,
    },
    read_walker_spark::getReadInterval,
    reference_context_native::ReferenceContext,
};
use ruhtsjdk::htsjdk::samtools::SAMRecord;
use rupicard_barclay::argparser::command_line_argument_parser::{
    ArgumentSpec as Spec, ParsedArguments,
};
use std::{
    ffi::OsString,
    fmt::Arguments,
    io::{self, BufWriter, Write},
    process::ExitCode,
};
#[path = "ExamplePartialReadWalker.rs"]
mod partial;
#[cfg(feature = "preview-file-tools")]
#[path = "ExampleReadWalkerWithVariants.rs"]
mod variants;
type Output = BufWriter<Box<dyn Write + Send>>;
struct ExampleReadWalkerWithReference {
    output: Output,
    reference: Option<ReferenceContext>,
}
fn write_error(error: io::Error) -> Failure {
    Failure(2, format!("Could not write read output: {error}"))
}
fn open_output(args: &ParsedArguments<'_>) -> HtsResult<Output> {
    let stream: Box<dyn Write + Send> = match GATKPath::fromArguments(args, "output")? {
        Some(path) => path.getOutputStream()?,
        None => Box::new(io::stdout()),
    };
    Ok(BufWriter::new(stream))
}
fn write_read(out: &mut Output, read: &SAMRecord, prefix: Arguments<'_>) -> HtsResult<()> {
    let (contig, start, end) = if mapped(read) {
        (
            read.getReferenceName(),
            read.getAlignmentStart(),
            read.getAlignmentEnd()
                .map_err(crate::queryname_sam::sam_error)?,
        )
    } else {
        ("null", UNSET_POSITION, UNSET_POSITION)
    };
    let bases = read
        .tryGetReadBases()
        .map_err(|e| Failure(3, e.to_string()))?;
    let seq = bases
        .filter(|s| !s.is_empty())
        .unwrap_or(NULL_SEQUENCE_STRING.as_bytes());
    writeln!(out, "{prefix} at {contig}:{start}-{end}:").map_err(write_error)?;
    out.write_all(seq).map_err(write_error)?;
    out.write_all(b"\n").map_err(write_error)
}
impl ExampleReadWalkerWithReference {
    fn start(args: &ParsedArguments<'_>) -> HtsResult<Self> {
        let reference = GATKPath::fromArguments(args, "reference")?
            .map(|p| ReferenceContext::new(p.toPath()?))
            .transpose()?;
        Ok(Self {
            output: open_output(args)?,
            reference,
        })
    }
    fn apply(&mut self, read: SAMRecord) -> HtsResult<()> {
        write_read(&mut self.output, &read, format_args!("Read"))?;
        if let Some(reference) = &mut self.reference {
            // A supplied reference still produces an empty context line for unmapped reads.
            let interval = getReadInterval(&read)?;
            let mut context = ReadReferenceContext {
                interval: interval.as_ref(),
                reference: Some(reference),
            };
            let bases = context.getBases()?;
            self.output
                .write_all(b"Reference Context:\n")
                .map_err(write_error)?;
            self.output.write_all(bases.as_ref()).map_err(write_error)?;
            self.output.write_all(b"\n").map_err(write_error)?;
        }
        self.output.write_all(b"\n").map_err(write_error)
    }
    fn close(&mut self) -> HtsResult<()> {
        let written = self.output.flush().map_err(write_error);
        let closed = self
            .reference
            .take()
            .map_or(Ok(()), ReferenceContext::close);
        written.and(closed)
    }
    fn run(args: &ParsedArguments<'_>, reads: ReadTraversal<'_>) -> HtsResult<()> {
        reads.traverse_partial(
            args,
            |_| Self::start(args),
            |_| Ok(()),
            Self::apply,
            Self::close,
            |_, _| false,
        )
    }
}
fn bind(args: &ParsedArguments<'_>, early: bool) -> HtsResult<ReadToolOptions> {
    let options = ReadToolOptions::bind(args)?;
    if early && !args.has(partial::STOP_ON_READ_NAME) {
        return Err(Failure(
            1,
            "Argument stop-on-read-name was missing: Argument 'stop-on-read-name' is required"
                .into(),
        ));
    }
    if !args.has("input") {
        return Err(Failure(
            1,
            "Argument input was missing: Argument 'input' is required".into(),
        ));
    }
    library::check_header_arguments(args)?;
    Ok(options)
}
pub(crate) fn run_os(tool: &str, args: &[OsString]) -> Option<ExitCode> {
    let usage = match tool {
        "ExampleReadWalkerWithReference" => ToolUsage::ExampleReadWalkerWithReference,
        "ExamplePartialReadWalker" => ToolUsage::ExamplePartialReadWalker,
        #[cfg(feature = "preview-file-tools")]
        "ExampleReadWalkerWithVariants" => ToolUsage::ExampleReadWalkerWithVariants,
        _ => return None,
    };
    let early = matches!(usage, ToolUsage::ExamplePartialReadWalker);
    let mut specs = sam_specs(
        false,
        &[
            SEQUENCE_DICTIONARY,
            Spec::new(
                crate::config_factory_native::GATK_CONFIG_FILE_OPTION,
                "",
                false,
                false,
            ),
            Spec::new("help", "h", true, true),
        ],
    );
    ReadToolOptions::extend_inherited(&mut specs);
    #[cfg(feature = "preview-file-tools")]
    if tool == "ExampleReadWalkerWithVariants" {
        specs.extend([
            crate::optional_variant_input_argument_collection::ARGUMENT,
            Spec::new(
                "groupVariantsBySource",
                "groupVariantsBySource",
                true,
                false,
            ),
        ]);
    }
    if early {
        specs.push(Spec::new(partial::STOP_ON_READ_NAME, "", false, false));
    }
    for spec in &mut specs {
        ReadToolOptions::preserve_flag_alias(spec);
        if matches!(spec.name, "input" | "output") {
            spec.required = false;
        }
        if matches!(
            spec.name,
            "input" | "output" | "reference" | "read-index" | "tmp-dir"
        ) {
            spec.taggable = true;
        }
    }
    Some(crate::main_program::run_named(tool, args, |argv| {
        run_cli_with_usage(
            argv,
            &specs,
            crate::gkl_bgzf::Level::Writer,
            Some(usage),
            |parsed| {
                bind(parsed, early)
                    .inspect_err(|e| ReadToolOptions::binding_error(parsed, usage, e))
            },
            |parsed, _temp, opts| {
                let reads = opts.open(parsed, usage)?;
                #[cfg(feature = "preview-file-tools")]
                if tool == "ExampleReadWalkerWithVariants" {
                    return variants::traverse(reads, parsed, _temp);
                }
                if early {
                    partial::run(parsed, reads)
                } else {
                    ExampleReadWalkerWithReference::run(parsed, reads)
                }
            },
        )
    }))
}
