//! FastaReferenceMaker.java, local indexed FASTA input and RuHTSJDK output.
#![allow(non_snake_case)]

use crate::{
    failure::{Failure, HtsResult},
    interval_argument_collection_native::IntervalArgumentCollection,
    reference_walker_native::{scalar, traverse, ReferenceWalker},
    simple_interval::SimpleInterval,
    variant_walker::native::{arguments, report, user},
};
use ruhtsjdk::htsjdk::{
    io::{HtsPath, IOPath},
    samtools::reference::{
        FastaReferenceWriter, FastaReferenceWriterBuilder, FastaReferenceWriterError,
    },
};
use std::{ffi::OsStr, process::ExitCode};

pub(crate) struct FastaReferenceMaker<'a> {
    output: &'a str,
    basesPerLine: i32,
    writer: Option<FastaReferenceWriter<'static>>,
    contigCount: i32,
    currentSequenceStartPosition: i32,
    lastPosition: Option<SimpleInterval>,
    sequence: Vec<u8>,
}

fn writerException(error: FastaReferenceWriterError) -> Failure {
    Failure(3, format!("{}: {error}", error.className()))
}

impl<'a> FastaReferenceMaker<'a> {
    pub(crate) fn new(output: &'a str, width: Option<&str>) -> HtsResult<Self> {
        let basesPerLine = match width {
            None => FastaReferenceWriter::DEFAULT_BASES_PER_LINE,
            Some(value) => value.parse().map_err(|_| Failure(1, format!(
                "Argument line-width has a bad value: {value}. Failure constructing 'Integer' from the string '{value}'."
            )))?,
        };
        Ok(Self {
            output,
            basesPerLine,
            writer: None,
            contigCount: 0,
            currentSequenceStartPosition: 0,
            lastPosition: None,
            sequence: Vec::with_capacity(10_000),
        })
    }

    // Input chunks are gapless and sorted. A change in the reference cache
    // never starts a new output record. Neither do adjacent -L intervals.
    pub(crate) fn addToReference(
        &mut self,
        contig: &str,
        start: i32,
        end: i32,
        bases: &[u8],
    ) -> HtsResult<()> {
        self.advancePosition(contig, start, end)?;
        self.sequence.extend_from_slice(bases);
        Ok(())
    }

    fn advancePosition(&mut self, contig: &str, start: i32, end: i32) -> HtsResult<()> {
        if let Some(previous) = &self.lastPosition {
            if previous.getContig() != contig || start > previous.getEnd().saturating_add(1) {
                self.finalizeSequence()?;
                self.initializeNewSequence(start);
            }
        } else {
            self.initializeNewSequence(start);
        }
        self.lastPosition = Some(SimpleInterval::new(Some(contig), end, end).map_err(user)?);
        Ok(())
    }

    fn finalizeSequence(&mut self) -> HtsResult<()> {
        let last = self.lastPosition.as_ref().ok_or_else(|| Failure(3,
            "java.lang.NullPointerException: Cannot invoke \"org.broadinstitute.hellbender.utils.SimpleInterval.getContig()\" because \"this.lastPosition\" is null".into()
        ))?;
        let description = format!(
            "{}:{}-{}",
            last.getContig(),
            self.currentSequenceStartPosition,
            last.getEnd()
        );
        let writer = self
            .writer
            .as_mut()
            .ok_or_else(|| Failure(3, "FASTA writer is not open".into()))?;
        writer
            .appendSequenceWithWidth(
                &self.contigCount.to_string(),
                description.as_str(),
                self.basesPerLine,
                &self.sequence,
            )
            .map_err(|error| match error {
                FastaReferenceWriterError::Io(_) => {
                    user(format!("Failed while writing {}.", self.output))
                }
                other => writerException(other),
            })?;
        Ok(())
    }

    fn initializeNewSequence(&mut self, start: i32) {
        self.contigCount = self.contigCount.wrapping_add(1);
        self.currentSequenceStartPosition = start;
        self.sequence.clear();
    }
}

impl ReferenceWalker for FastaReferenceMaker<'_> {
    fn onTraversalStart(&mut self) -> HtsResult<()> {
        let output = HtsPath::new(self.output).map_err(user)?;
        let path = output.toPath().map_err(user)?;
        let writer = FastaReferenceWriterBuilder::new()
            .setFastaFile(path)
            .setBasesPerLine(self.basesPerLine)
            .build()
            .map_err(|error| match error {
                FastaReferenceWriterError::Io(_) => user(format!(
                    "Couldn't create {}, encountered exception: {}",
                    self.output,
                    path.display()
                )),
                other => writerException(other),
            })?;
        self.writer = Some(writer);
        Ok(())
    }

    fn apply(&mut self, contig: &str, start: i32, bases: &[u8]) -> HtsResult<()> {
        let end = (i64::from(start) + bases.len() as i64 - 1) as i32;
        self.addToReference(contig, start, end, bases)
    }

    fn onTraversalSuccess(&mut self) -> HtsResult<()> {
        self.finalizeSequence()
    }

    fn closeTool(&mut self) -> HtsResult<()> {
        if let Some(mut writer) = self.writer.take() {
            match writer.close() {
                Ok(()) | Err(FastaReferenceWriterError::IllegalState(_)) => {}
                Err(FastaReferenceWriterError::Io(e)) => {
                    return Err(user(format!("Failed to write fasta due to {e}")))
                }
                Err(e) => return Err(writerException(e)),
            }
        }
        Ok(())
    }
}

fn instanceMain(args: &[impl AsRef<OsStr>]) -> HtsResult<()> {
    let (mut reference, mut output, mut width) = (None, None, None);
    let mut intervals = IntervalArgumentCollection::default();
    intervals.intervalStrings = arguments(args, |name, value| match name {
        "R" | "reference" => scalar(&mut reference, "R/reference", value),
        "O" | "output" => scalar(&mut output, "O/output", value),
        "line-width" => scalar(&mut width, "line-width", value),
        _ => intervals.argument(name, value),
    })?;
    let output = output.ok_or("Argument output was missing: Argument 'output' is required")?;
    let path =
        reference.ok_or("Argument reference was missing: Argument 'reference' is required")?;
    let mut tool = FastaReferenceMaker::new(output, width)?;
    crate::gkl_bgzf::with_compression(crate::gkl_bgzf::Level::Launcher, false, || {
        traverse(path, &intervals, &mut tool)
    })
}

pub fn run(args: &[String]) -> Result<(), String> {
    instanceMain(args).map_err(|error| error.to_string())
}

pub fn run_cli(args: &[String]) -> ExitCode {
    run_os(args)
}

pub fn run_os(args: &[impl AsRef<OsStr>]) -> ExitCode {
    report(instanceMain(args))
}
