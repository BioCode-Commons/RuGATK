//! Print each covered locus with its optional reference base and overlapping variants.
#![allow(non_snake_case)]
use super::{
    close_tracks, tracks, user, FeatureDataSource, HtsResult, LocusWalker, ParsedArguments, Spec,
};
use crate::{gatk_path::GATKPath, locus_walker_context::LocusWalkerContext};
use ruhtsjdk::htsjdk::samtools::{SAMFileHeader, SAMSequenceDictionary};
use std::io::{self, BufWriter, Write};

pub(super) struct ExampleLocusWalker {
    out: BufWriter<Box<dyn Write + Send>>,
    variants: Vec<FeatureDataSource>,
}
impl LocusWalker for ExampleLocusWalker {
    const REQUIRES_OUTPUT: bool = false;
    const ARGUMENTS: &'static [Spec<'static>] =
        &[Spec::new("variant", "V", false, true).taggable()];
    fn getDefaultReadFilters() -> &'static [&'static str] {
        &["WellformedReadFilter", "MappedReadFilter"]
    }
    fn needsReadNames(_: &ParsedArguments) -> bool {
        false
    }
    fn onTraversalStart(
        args: &ParsedArguments,
        header: &SAMFileHeader,
        dictionary: &SAMSequenceDictionary,
    ) -> HtsResult<Self> {
        let reference = args.get("reference").map(|_| dictionary);
        let variants = tracks(args, reference, Some(header.getSequenceDictionary()), false)?;
        let stream: Box<dyn Write + Send> = match GATKPath::fromArguments(args, "output")? {
            Some(path) => path.getOutputStream()?,
            None => Box::new(io::stdout()),
        };
        Ok(Self {
            out: BufWriter::new(stream),
            variants,
        })
    }
    fn apply(&mut self, context: LocusWalkerContext<'_>) -> HtsResult<()> {
        write_locus(&mut self.out, &mut self.variants, context)
    }
    fn closeTool(mut self) -> HtsResult<()> {
        self.out
            .flush()
            .map_err(user)
            .and(close_tracks(&mut self.variants))
    }
}

pub(super) fn write_locus(
    out: &mut impl Write,
    variants: &mut [FeatureDataSource],
    context: LocusWalkerContext<'_>,
) -> HtsResult<()> {
    let (name, pos) = (context.contig, context.start);
    writeln!(
        out,
        "Current locus {name}:{pos} (coverage={})",
        context.getAlignmentContext().len()
    )
    .map_err(user)?;
    if let Some(base) = context.getReferenceContext() {
        writeln!(out, "\tReference base(s): {}", char::from(base)).map_err(user)?;
    }
    let mut first = true;
    for track in variants {
        for v in track.getValues(name, pos, pos, 1000)? {
            if first {
                writeln!(out, "\tOverlapping variant(s):").map_err(user)?;
                first = false;
            }
            write!(
                out,
                "\t\t{}:{}-{}, Ref:{}, Alt(s):[",
                v.getContig(),
                v.getStart(),
                v.getEnd(),
                v.getReference()
            )
            .map_err(user)?;
            for (i, allele) in v.getAlternateAlleles().iter().enumerate() {
                if i != 0 {
                    write!(out, ", ").map_err(user)?;
                }
                write!(out, "{allele}").map_err(user)?;
            }
            writeln!(out, "]").map_err(user)?;
        }
    }
    writeln!(out).map_err(user)
}
