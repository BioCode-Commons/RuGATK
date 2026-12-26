//! LocusWalker lifecycle for tools that need the individual reads at each locus.
#![allow(non_snake_case)]
use crate::{
    copy_number_argument_validation_utils::integer,
    failure::{Failure, HtsResult},
    gatk_tool_native::sequences,
    locus_walker_context::{ContextIterator, LocusWalkerContext},
    locus_walker_native::MAX_DEPTH_PER_SAMPLE_NAME,
    read_walker_native::{library, sam::makeReadFilter, setReadTraversalBounds, ReadsPathDataSource, ARGS},
    reference_context_native::ReferenceContext,
    sequence_dictionary_utils::validateDictionaries,
    simple_interval::SimpleInterval,
    variant_walker::native::user,
};
use ruhtsjdk::htsjdk::io::{HtsPath, IOPath};
use rupicard_barclay::argparser::command_line_argument_parser::{
    ArgumentSpec as Spec, ParsedArguments,
};
use std::{ffi::OsStr, process::ExitCode};

pub(crate) trait LocusWalker: Sized {
    const REQUIRES_REFERENCE: bool = false;
    const OUTPUT_LEVEL: crate::gkl_bgzf::Level = crate::gkl_bgzf::Level::Writer;
    const REQUIRES_INTERVALS: bool = false;
    const NEEDS_READ_GROUPS: bool = false;
    const REJECT_UNMAPPED: bool = false;
    const USE_PILEUP_CACHE: bool = false;
    const EMIT_EMPTY_LOCI: bool = false;
    const INCLUDE_NS: bool = false;
    const REQUIRES_OUTPUT: bool = true;
    const ARGUMENTS: &'static [Spec<'static>];
    fn getDefaultReadFilters() -> &'static [&'static str];
    fn needsReadNames(args: &ParsedArguments) -> bool;
    fn needsMateInformation(_args: &ParsedArguments) -> bool {
        false
    }
    fn validateHeader(_header: &ruhtsjdk::htsjdk::samtools::SAMFileHeader) -> HtsResult<()> {
        Ok(())
    }
    fn onTraversalStart(
        args: &ParsedArguments,
        _header: &ruhtsjdk::htsjdk::samtools::SAMFileHeader,
        _dictionary: &ruhtsjdk::htsjdk::samtools::SAMSequenceDictionary,
    ) -> HtsResult<Self>;
    fn apply(&mut self, context: LocusWalkerContext) -> HtsResult<()>;
    fn onTraversalSuccess(&mut self) -> HtsResult<()> {
        Ok(())
    }
    fn closeTool(self) -> HtsResult<()>;

    fn traverse(args: &ParsedArguments) -> HtsResult<()> {
        let depth = integer(args, MAX_DEPTH_PER_SAMPLE_NAME, 0)?;
        let mut filters = makeReadFilter(args, Self::getDefaultReadFilters())?;
        let reference = args.get("reference").map(HtsPath::new).transpose().map_err(user)?;
        let path = reference.as_ref().map(IOPath::toPath).transpose().map_err(user)?;
        let reference = path.map(ReferenceContext::new).transpose()?;
        let mut source = ReadsPathDataSource::new(args, path)?;
        source.prepare_sam_input(args);
        let header = source.getHeader();
        let dict = header.getSequenceDictionary();
        let master = reference.as_ref().map(ReferenceContext::getSequenceDictionary).transpose()?;
        let (mut regions, unmapped) = setReadTraversalBounds(args, master.unwrap_or(dict))?;
        if let Some(master) = master {
            if args.get("disable-sequence-dictionary-validation") != Some("true") {
                validateDictionaries(
                    "reference", &sequences(master)?, "reads", &sequences(dict)?, source.has_cram,
                )?;
            }
            // The reference resolves user intervals, but the BAM index uses
            // the contig order of the merged read header.
            for region in &mut regions {
                let name = master.getSequenceByIndex(region.referenceIndex)
                    .and_then(|s| s.getSequenceName()).ok_or("Unknown reference contig")?;
                region.referenceIndex = dict.getSequenceIndex(name);
                if region.referenceIndex < 0 {
                    return Err(user(format!("Contig {name} not found in reads dictionary")));
                }
            }
            regions.sort_by_key(|r| (r.referenceIndex, r.start));
        }
        source.setTraversalBounds(&regions, unmapped)?;
        let intervals = regions.iter().map(|region| {
            let name = dict.getSequenceByIndex(region.referenceIndex)
                .and_then(|seq| seq.getSequenceName());
            SimpleInterval::new(name, region.start, region.end).map_err(user)
        }).collect::<HtsResult<Vec<_>>>()?;
        let bounded = !intervals.is_empty() || unmapped;
        let empty = if Self::EMIT_EMPTY_LOCI {
            let requested = if bounded {
                intervals.clone()
            } else {
                master.unwrap_or(dict).getSequences().iter().map(|sequence| {
                    SimpleInterval::new(sequence.getSequenceName(), 1, sequence.getSequenceLength())
                        .map_err(user)
                }).collect::<HtsResult<Vec<_>>>()?
            };
            Some(crate::interval_alignment_context_iterator_native::IntervalAlignmentContextIterator::new(requested))
        } else {
            None
        };
        Self::validateHeader(header)?;
        let mut tool = Self::onTraversalStart(args, header, master.unwrap_or(dict))?;
        let result = (|| {
            if depth < 0 {
                return Err(Failure(1, format!(
                    "Argument max-depth-per-sample has a bad value: {depth}. should be a positive number"
                )));
            }
            let mut contexts = ContextIterator::new(
                source.getHeader(), bounded.then_some(intervals.as_slice()), reference,
                Self::needsReadNames(args), None,
            )?;
            if Self::NEEDS_READ_GROUPS {
                contexts.enableReadGroups(source.getHeader());
            }
            contexts.setEmitEmptyLoci(empty);
            contexts.setIncludeNs(Self::INCLUDE_NS);
            contexts.setPileupCache(Self::USE_PILEUP_CACHE);
            contexts.setNeedsMateInformation(Self::needsMateInformation(args));
            if depth > 0 {
                let manager = crate::read_state_manager_native::ReadStateManager::new(
                    contexts.sampleCount(), depth,
                );
                let mut state = (manager, &mut contexts, &mut tool);
                source.traverse_owned(&regions, unmapped, &mut filters, &mut state,
                    |(manager, contexts, tool), read| {
                        if Self::REJECT_UNMAPPED && !crate::read_walker_native::mapped(&read) {
                            manager.collectPendingReads(contexts, &mut |context| tool.apply(context))?;
                            return contexts.rejectUnmappedRead(&mut |context| tool.apply(context));
                        }
                        manager.submitRead(read, contexts, &mut |context| tool.apply(context))
                    })?;
                let (mut manager, contexts, tool) = state;
                manager.collectPendingReads(contexts, &mut |context| tool.apply(context))?;
            } else {
                let mut state = (&mut contexts, &mut tool);
                source.traverse(&regions, unmapped, &mut filters, &mut state,
                    |(contexts, tool), read| {
                        if Self::REJECT_UNMAPPED && !crate::read_walker_native::mapped(read) {
                            return contexts.rejectUnmappedRead(&mut |context| tool.apply(context));
                        }
                        contexts.addRead(read, &mut |context| tool.apply(context))
                    })?;
            }
            contexts.finish(&mut |context| tool.apply(context))?;
            tool.onTraversalSuccess()
        })();
        let closed = tool.closeTool();
        result.and(closed)
    }

    fn run_os(args: &[impl AsRef<OsStr>]) -> ExitCode {
        let mut specs = ARGS.to_vec();
        for spec in &mut specs {
            match spec.name {
                "output" => spec.required = Self::REQUIRES_OUTPUT,
                "intervals" => spec.required = Self::REQUIRES_INTERVALS,
                "reference" => spec.required = Self::REQUIRES_REFERENCE,
                _ => {}
            }
        }
        specs.extend([
            Spec::new(MAX_DEPTH_PER_SAMPLE_NAME, MAX_DEPTH_PER_SAMPLE_NAME, false, false),
            Spec::new("use-jdk-deflater", "jdk-deflater", true, false),
            Spec::new("use-jdk-inflater", "jdk-inflater", true, false),
        ]);
        specs.extend_from_slice(Self::ARGUMENTS);
        specs.extend(library::ARGUMENTS.iter().map(|(spec, _)| *spec));
        crate::queryname_sam::run_cli_with_level(args, &specs, Self::OUTPUT_LEVEL, Self::traverse)
    }
}
