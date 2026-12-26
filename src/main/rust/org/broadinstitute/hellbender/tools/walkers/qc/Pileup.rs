//! Pileup.java, with local indexed VCF metadata and full read details.
#![allow(non_snake_case)]
use crate::{
    failure::{Failure, HtsResult},
    locus_walker_context::{FeatureInput, LocusWalkerContext, PileupElement},
    locus_walker_contexts::LocusWalker,
    variant_walker::native::user,
};
use rupicard_barclay::argparser::command_line_argument_parser::{
    ArgumentSpec as Spec, ParsedArguments,
};
use std::{
    ffi::OsStr,
    fs::File,
    io::{self, BufWriter, Write},
    process::ExitCode,
};

struct Pileup {
    showVerbose: bool,
    outputInsertLength: bool,
    metadata: Vec<FeatureInput>,
    out: BufWriter<File>,
    features: String,
    line: Vec<u8>,
}

fn writerError(error: io::Error) -> Failure {
    Failure(3, error.to_string())
}

impl Pileup {
    fn getFeaturesString(&mut self, context: &LocusWalkerContext) -> HtsResult<()> {
        self.features.clear();
        context.getFeatureContext(&mut self.metadata, &mut self.features)?;
        if !self.features.is_empty() {
            self.features.push(']');
        }
        Ok(())
    }

    fn insertLengthOutput(line: &mut Vec<u8>, rows: &[PileupElement]) -> io::Result<()> {
        for (i, p) in rows.iter().filter(|p| !p.deletion).enumerate() {
            if i != 0 {
                line.push(b',');
            }
            write!(line, "{}", p.fragmentLength)?;
        }
        Ok(())
    }

    fn createVerboseOutput(line: &mut Vec<u8>, rows: &[PileupElement]) -> io::Result<()> {
        // The Java caller has already removed every deletion, including
        // when a locus consists entirely of deletions.
        line.extend_from_slice(b"0 ");
        for (i, p) in rows.iter().filter(|p| !p.deletion).enumerate() {
            if i != 0 {
                line.push(b',');
            }
            let read = p
                .read
                .as_ref()
                .ok_or_else(|| io::Error::other("Missing verbose read data"))?;
            write!(
                line,
                "{}@{}@{}@{}",
                read.name, p.offset, read.length, read.mappingQuality
            )?;
        }
        Ok(())
    }
}

impl LocusWalker for Pileup {
    const ARGUMENTS: &'static [Spec<'static>] = &[
        Spec::new("show-verbose", "verbose", true, false),
        Spec::new("metadata", "metadata", false, true).taggable(),
        Spec::new("output-insert-length", "output-insert-length", true, false),
    ];

    fn getDefaultReadFilters() -> &'static [&'static str] {
        &[
            "WellformedReadFilter",
            "MappedReadFilter",
            "NotDuplicateReadFilter",
            "PassesVendorQualityCheckReadFilter",
            "NotSecondaryAlignmentReadFilter",
        ]
    }

    fn needsReadNames(args: &ParsedArguments) -> bool {
        args.get("show-verbose") == Some("true")
    }

    fn onTraversalStart(
        args: &ParsedArguments,
        _header: &ruhtsjdk::htsjdk::samtools::SAMFileHeader,
        _dictionary: &ruhtsjdk::htsjdk::samtools::SAMSequenceDictionary,
    ) -> HtsResult<Self> {
        let metadata = args
            .values("metadata")
            .iter()
            .map(|s| FeatureInput::local(s))
            .collect::<HtsResult<Vec<_>>>()?;
        let name = args.get("output").ok_or("Missing output")?;
        let file = File::create(name).map_err(|error| {
            let path = std::path::absolute(name).unwrap_or_else(|_| name.into());
            let description = error.to_string();
            let reason = description
                .split(" (os error ")
                .next()
                .unwrap_or(&description);
            user(format!(
                "Couldn't write file {} because exception {name} ({reason})",
                path.display()
            ))
        })?;
        Ok(Self {
            showVerbose: Self::needsReadNames(args),
            outputInsertLength: args.get("output-insert-length") == Some("true"),
            metadata,
            out: BufWriter::new(file),
            features: String::new(),
            line: Vec::new(),
        })
    }

    fn apply(&mut self, context: LocusWalkerContext) -> HtsResult<()> {
        self.getFeaturesString(&context)?;
        let rows = context.getAlignmentContext();
        let line = &mut self.line;
        line.clear();
        write!(
            line,
            "{} {} {} ",
            context.contig,
            context.start,
            char::from(context.getReferenceContext().unwrap_or(b'N'))
        )
        .map_err(writerError)?;
        line.extend(rows.iter().filter(|p| !p.deletion).map(|p| p.base));
        line.push(b' ');
        line.extend(
            rows.iter()
                .filter(|p| !p.deletion)
                .map(|p| p.quality.wrapping_add(33)),
        );
        line.push(b' ');
        line.extend_from_slice(self.features.as_bytes());
        if self.outputInsertLength {
            line.push(b' ');
            Self::insertLengthOutput(line, rows).map_err(writerError)?;
        }
        if self.showVerbose {
            line.push(b' ');
            Self::createVerboseOutput(line, rows).map_err(writerError)?;
        }
        line.push(b'\n');
        self.out.write_all(line).map_err(writerError)
    }

    fn closeTool(mut self) -> HtsResult<()> {
        self.out.flush().map_err(writerError)?;
        for input in self.metadata {
            input.close()?;
        }
        Ok(())
    }
}

pub fn run_os(args: &[impl AsRef<OsStr>]) -> ExitCode {
    Pileup::run_os(args)
}
