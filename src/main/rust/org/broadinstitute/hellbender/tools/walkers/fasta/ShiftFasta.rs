//! ShiftFasta.java, local FASTA, lift-back chains and optional interval lists.
#![allow(non_snake_case)]
use crate::{
    failure::{Failure, HtsResult},
    gatk_tool_native::sequences,
    queryname_sam::exception,
    reference_context_native::ReferenceContext,
    required_interval_argument_collection::resolveIntervals,
    variant_walker::native::user,
};
use ruhtsjdk::htsjdk::{
    io::{HtsPath, IOPath},
    samtools::reference::{
        FastaReferenceWriter, FastaReferenceWriterBuilder, FastaReferenceWriterError,
    },
};
use rupicard_barclay::argparser::command_line_argument_parser::{
    ArgumentSpec as Spec, ParsedArguments,
};
use rupicard_jdk::java::lang::{integer::parseInt, j_str::JStr};
use std::{ffi::OsStr, fs::File, io::{self, BufWriter, Write}, process::ExitCode};

const OPTIONS: &[Spec<'static>] = &[
    Spec::new("output", "O", false, false).required(),
    Spec::new("shift-back-output", "", false, false).required(),
    Spec::new("reference", "R", false, false).required().taggable(),
    Spec::new("shift-offset-list", "", false, true),
    Spec::new("interval-file-name", "", false, false),
    Spec::new("line-width", "", false, false),
    Spec::new("intervals", "L", false, true).suppress_file_expansion(),
    Spec::new("exclude-intervals", "XL", false, true).suppress_file_expansion(),
    Spec::new("interval-set-rule", "isr", false, false),
    Spec::new("interval-merging-rule", "imr", false, false),
    Spec::new("interval-padding", "ip", false, false),
    Spec::new("interval-exclusion-padding", "ixp", false, false),
    Spec::new("verbosity", "verbosity", false, false),
    Spec::new("QUIET", "", true, false),
    Spec::new("tmp-dir", "", false, false).taggable(),
    Spec::new("use-jdk-deflater", "jdk-deflater", true, false),
    Spec::new("use-jdk-inflater", "jdk-inflater", true, false),
    Spec::new("gcs-max-retries", "gcs-retries", false, false),
    Spec::new("gcs-project-for-requester-pays", "", false, false),
];

struct ShiftFasta {
    refWriter: FastaReferenceWriter<'static>,
    chainFileWriter: BufWriter<File>,
    intervals: Option<(BufWriter<File>, BufWriter<File>)>,
    basesPerLine: i32,
    chainId: i32,
}

fn number(name: &str, raw: &str) -> HtsResult<i32> {
    parseInt(&JStr::from(raw)).map_err(|_| Failure(1, format!(
        "Argument {name} has a bad value: {raw}. Failure constructing 'Integer' from the string '{raw}'.")))
}

fn message(error: &io::Error) -> String {
    error.to_string().split(" (os error ").next().unwrap_or_default().to_owned()
}

fn fastaError(e: FastaReferenceWriterError, description: &str) -> Failure {
    match e {
        FastaReferenceWriterError::Io(e) => user(format!("Failed to write {description} due to {}", message(&e))),
        other => exception(other.className(), other),
    }
}

impl ShiftFasta {
    fn onTraversalStart(args: &ParsedArguments<'_>, width: i32) -> HtsResult<Self> {
        let output = args.get("output").unwrap();
        let spec = HtsPath::new(output).map_err(user)?;
        let path = spec.toPath().map_err(user)?;
        let cannotCreate = |reason: String| user(format!(
            "Couldn't create {output}, encountered exception: {reason}"));
        let mut writer = FastaReferenceWriterBuilder::new()
            .setFastaFile(path)
            .setBasesPerLine(width)
            .build()
            .map_err(|error| match error {
                FastaReferenceWriterError::Io(_) => cannotCreate(path.display().to_string()),
                other => exception(other.className(), other),
            })?;
        let open = |file: &str| File::create(file).map(BufWriter::new)
            .map_err(|e| cannotCreate(format!("{file} ({})", message(&e))));
        let others = (|| -> HtsResult<_> {
            let chain = open(args.get("shift-back-output").unwrap())?;
            let intervals = if let Some(stem) = args.get("interval-file-name") {
                Some((open(&format!("{stem}.intervals"))?, open(&format!("{stem}.shifted.intervals"))?))
            } else { None };
            Ok((chain, intervals))
        })();
        let (chainFileWriter, intervals) = match others {
            Ok(writers) => writers,
            Err(original) => {
                // GATK preserves the original startup error over any close error.
                let _ = writer.close();
                return Err(original);
            }
        };
        Ok(Self { refWriter: writer, chainFileWriter, intervals, basesPerLine: width, chainId: 1 })
    }

    fn traverse(&mut self, reference: &mut ReferenceContext, offsets: &[i32]) -> HtsResult<()> {
        let dict = reference.getSequenceDictionary()?;
        if dict.getReferenceLength() > i64::from(i32::MAX) {
            return Err(user("Bad input: Reference length is too long"));
        }
        let contigs = sequences(dict)?;
        if !offsets.is_empty() && offsets.len() != contigs.len() {
            return Err(user(format!(
                "Bad input: Shift offset list size {} must equal number of contigs in the reference {}",
                offsets.len(), contigs.len())));
        }
        for (i, (name, length)) in contigs.into_iter().enumerate() {
            let offset = offsets.get(i).copied().unwrap_or(length / 2);
            self.shiftContig(reference, &name, length, offset)?;
        }
        Ok(())
    }

    fn shiftContig(&mut self, reference: &mut ReferenceContext, name: &str, length: i32, offset: i32) -> HtsResult<()> {
        // Offset zero, negative, or at/past the end omits this contig entirely.
        if offset > 0 && offset < length {
            let count = reference.withContigBases(name, length, |bases| {
                let (prefix, suffix) = bases.split_at_checked(offset as usize).ok_or_else(||
                    exception("java.lang.IllegalArgumentException", format!("{offset} > {}", bases.len())))?;
                self.addToShiftedReference(name, prefix, suffix)?;
                Ok(bases.len() as i32)
            })?;
            self.addToChainFile(name, length, offset, count)?;
            self.addToIntervalFiles(name, offset, length)?;
        }
        Ok(())
    }

    fn addToShiftedReference(&mut self, name: &str, start: &[u8], end: &[u8]) -> HtsResult<()> {
        self.refWriter.startSequenceWithWidth(name, self.basesPerLine)
            .and_then(|writer| writer.appendBases(end))
            .and_then(|writer| writer.appendBases(start))
            .map_err(|e| fastaError(e, "shifted reference"))?;
        Ok(())
    }

    fn createChainString(
        name: &str, score: i32, length: i32, span: (i32, i32), shifted: (i32, i32), id: i32,
    ) -> String {
        format!(
            "chain\t{score}\t{name}\t{length}\t+\t{}\t{}\t{name}\t{length}\t+\t{}\t{}\t{id}",
            shifted.0, shifted.1, span.0, span.1
        )
    }

    fn addToChainFile(&mut self, name: &str, length: i32, offset: i32, bases: i32) -> HtsResult<()> {
        let back = bases - offset;
        for (score, span, shifted, size) in [
            (back, (offset, bases), (0, back), back),
            (offset - 1, (0, offset), (back, bases), offset),
        ] {
            let chain = Self::createChainString(name, score, length, span, shifted, self.chainId);
            self.chainId = self.chainId.wrapping_add(1);
            writeln!(self.chainFileWriter, "{chain}\n{size}\n")
                .map_err(|e| user(format!("Failed to write chainFile due to {}", message(&e))))?;
        }
        Ok(())
    }

    fn addToIntervalFiles(&mut self, name: &str, offset: i32, length: i32) -> HtsResult<()> {
        if let Some((regular, shifted)) = &mut self.intervals {
            let start = offset / 2;
            let end = start + length / 2 - 1;
            writeln!(regular, "{name}:{start}-{end}")
                .and_then(|_| writeln!(shifted, "{name}:{start}-{}", end + length % 2))
                .map_err(|e| user(format!("Failed to write interval files due to {}", message(&e))))?;
        }
        Ok(())
    }

    fn closeTool(mut self) -> HtsResult<()> {
        self.refWriter.close().map_err(|e| fastaError(e, "fasta"))?;
        self.chainFileWriter.flush()
            .map_err(|e| user(format!("Failed to write chain file due to {}", message(&e))))?;
        if let Some((mut regular, mut shifted)) = self.intervals {
            regular.flush().and_then(|_| shifted.flush())
                .map_err(|e| user(format!("Failed to write intervals due to {}", message(&e))))?;
        }
        Ok(())
    }
}

fn doWork(args: &ParsedArguments<'_>, offsets: &[i32], width: i32) -> HtsResult<()> {
    let path = HtsPath::new(args.get("reference").unwrap()).map_err(user)?;
    let mut reference = ReferenceContext::new(path.toPath().map_err(user)?)?;
    let result = (|| -> HtsResult<()> {
        // GATKTool resolves interval arguments during startup. ShiftFasta
        // still traverses the entire dictionary in reference order.
        let specs: Vec<_> = args.values("intervals").iter().map(String::as_str).collect();
        resolveIntervals(&specs, args, reference.getSequenceDictionary()?)?;
        let mut tool = ShiftFasta::onTraversalStart(args, width)?;
        let result = tool.traverse(&mut reference, offsets);
        result.and(tool.closeTool())
    })();
    result.and(reference.close())
}

pub fn run_os(args: &[impl AsRef<OsStr>]) -> ExitCode {
    let usage = crate::main_program::ToolUsage::from_pages("ShiftFasta");
    let bind = |parsed: &ParsedArguments| -> HtsResult<_> {
        let offsets = parsed.values("shift-offset-list").iter()
            .map(|value| number("shift-offset-list", value)).collect::<HtsResult<Vec<_>>>()?;
        let width = crate::flow_based_argument_collection_native::integerArg(
            parsed, "line-width", FastaReferenceWriter::DEFAULT_BASES_PER_LINE,
        )?;
        let level = crate::logging_utils::bindVerbosity(parsed.get("verbosity"))?;
        let retries = crate::read_walker_native::bindReadRetries(parsed)?;
        Ok((level, retries, offsets, width))
    };
    crate::queryname_sam::run_cli_with_usage(
        args,
        OPTIONS,
        crate::gkl_bgzf::Level::Launcher,
        usage,
        |parsed| bind(parsed).inspect_err(|err| {
            if err.0 == 1 {
                if let Some(page) = usage {
                    page.print_parse_error_usage();
                }
            }
        }),
        |parsed, _, (level, retries, offsets, width)| {
            crate::logging_utils::withBoundVerbosity(level, || {
                crate::command_line_program_native::validateGcsMaxRetries(retries)?;
                if crate::logging_utils::warnEnabled() {
                    crate::tool_status::warnOnToolStatus("ShiftFasta", crate::tool_status::ToolStatus::Beta);
                }
                doWork(parsed, &offsets, width)
            })
        },
    )
}
