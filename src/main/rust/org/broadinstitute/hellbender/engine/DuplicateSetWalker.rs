//! DuplicateSetWalker.java. A molecular family spans consecutive reads with
//! the same numeric MI prefix, irrespective of strand.
#![allow(non_snake_case)]
use crate::{
    failure::{Failure, HtsResult},
    molecule_id::MoleculeID,
    apply_bqsr_unique_arguments::integer,
    gatk_tool_native::{initialize_reference, load_master_for_reads, InputHeaders},
    main_program::ToolUsage,
    queryname_sam::{exception, scalarGATKPath},
    read_walker_native::{
        filter_options::native::checkResolvedInstances,
        sam::{resolveReadFiltersWithStringency, report_filter_counts, ReadToolOptions},
        Predicate, ReadsPathDataSource,
    },
    required_interval_argument_collection::ReadIntervalOptions,
    reads_with_same_umi::ReadsWithSameUMI,
};
use ruhtsjdk::htsjdk::{
    io::{HtsPath, IOPath},
    samtools::{QueryInterval, SAMFileHeader, SAMRecord, SAMSequenceDictionary, SAMSequenceRecord},
};
use rupicard_barclay::argparser::command_line_argument_parser::ParsedArguments;

pub(crate) const MIN_REQUIRED_READS_NAME: &str = "min-reads";
pub(crate) const MIN_REQUIRED_READS_PER_STRAND_NAME: &str = "min-per-strand-reads";

const DEFAULT_MINIMUM_READS_PER_SET: usize = 1;
const DEFAULT_MINIMUM_READS_PER_STRAND: usize = 0;

pub(crate) struct DuplicateSetWalker {
    minimumRequiredReadsPerUMI: usize,
    minimumRequiredReadsPerStrand: usize,
    secondsBetweenProgressUpdates: f64,
    retries: i32,
    currentReadsWithSameUMI: Option<ReadsWithSameUMI>,
    intervals: Option<ReadIntervalOptions>,
}

impl DuplicateSetWalker {
    pub(crate) fn new<'a>(args: &'a ParsedArguments<'_>) -> HtsResult<(Self, Vec<Predicate<'a>>)> {
        let minimum = |name, default| -> HtsResult<usize> {
            let Some(raw) = args.get(name) else { return Ok(default) };
            if raw == "null" {
                return Err(Failure(1, format!("Illegal argument value: Argument '{name}' is not a nullable argument type.")));
            }
            let value = integer(name, raw)?;
            usize::try_from(value).map_err(|_| Failure(1, format!(
                "Argument {name} has a bad value: {value}. minimum allowed value 0")))
        };
        let minimumRequiredReadsPerUMI = minimum(MIN_REQUIRED_READS_NAME, DEFAULT_MINIMUM_READS_PER_SET)?;
        let minimumRequiredReadsPerStrand = minimum(MIN_REQUIRED_READS_PER_STRAND_NAME, DEFAULT_MINIMUM_READS_PER_STRAND)?;
        minimum("max-variants-per-shard", 0)?;
        let (retries, secondsBetweenProgressUpdates) = ReadToolOptions::parse_numeric(args)?;
        let walker = Self {
            minimumRequiredReadsPerUMI,
            minimumRequiredReadsPerStrand,
            secondsBetweenProgressUpdates,
            retries,
            currentReadsWithSameUMI: None,
            intervals: Some(ReadIntervalOptions::bind(args)?),
        };
        // A literal null clears a required input collection before plugin
        // resolution. A tagged null or a list-file entry is a path.
        let nulls = args.occurrences().filter(|item| *item == ("input", Some("null"))).count();
        if nulls != 0 && nulls > args.values("input").iter().zip(args.tags("input"))
            .filter(|(path, tag)| path.as_str() == "null" && tag.is_some()).count()
        {
            return Err(Failure(1, "Non \"null\" value must be provided for 'I/input'".into()));
        }
        // A required filter collection rejects a literal null at bind time.
        // Do not reject a text entry named "null" expanded from a list file.
        for (key, value) in args.occurrences() {
            if value != Some("null") { continue; }
            let alias = match key {
                "sample" => "sample/sample",
                "library" => "library/library",
                "read-name" | "black-listed-lanes" | "platform-filter-name"
                    | "read-group-black-list" | "keep-intervals" => key,
                _ => continue,
            };
            return Err(Failure(1, format!("Non \"null\" value must be provided for '{alias}'")));
        }
        let stringency = args.get("read-validation-stringency").filter(|v| *v != "null");
        let filters = resolveReadFiltersWithStringency(
            args, Self::getDefaultReadFilters(), 10, None, stringency, true,
        )?;
        for name in ["output", "input"] {
            if args.get(name).is_none() {
                return Err(Failure(1, format!(
                    "Argument {name} was missing: Argument '{name}' is required"
                )));
            }
        }
        Ok((walker, filters.predicates(args)?))
    }

    fn getDefaultReadFilters() -> &'static [&'static str] {
        const DEFAULTS: [&str; 6] = {
            let [mapq, mapped, primary, vendor, aligned] =
                DuplicateSetWalker::getDuplicateSetWalkerSpecificReadFilterList();
            ["WellformedReadFilter", mapq, mapped, primary, vendor, aligned]
        };
        &DEFAULTS
    }

    const fn getDuplicateSetWalkerSpecificReadFilterList() -> [&'static str; 5] {
        [
            "MappingQualityAvailableReadFilter",
            "MappedReadFilter",
            "NotSecondaryAlignmentReadFilter",
            "PassesVendorQualityCheckReadFilter",
            "NonZeroReferenceLengthAlignmentReadFilter",
        ]
    }

    pub(crate) fn traverse<T>(
        mut self,
        args: &ParsedArguments<'_>,
        mut filters: Vec<Predicate<'_>>,
        start: impl FnOnce(&SAMFileHeader) -> HtsResult<T>,
        apply: impl Fn(&mut T, ReadsWithSameUMI) -> HtsResult<()> + Copy,
        close: impl FnOnce(&mut T) -> HtsResult<()>,
    ) -> HtsResult<()> {
        if self.retries < 0 {
            return Err(exception("java.lang.IllegalArgumentException", "maxRetries must be >= 0"));
        }
        let master = load_master_for_reads(args)?;
        let reference = scalarGATKPath(args, "reference")
            .map(HtsPath::new).transpose().map_err(|e| Failure(2, e.to_string()))?;
        let path = reference.as_ref().map(IOPath::toPath).transpose()
            .map_err(|e| Failure(2, e.to_string()))?;
        let ref_dict = path.map(initialize_reference).transpose()?;
        let mut source = ReadsPathDataSource::open(args, path, true)?;
        let reads = source.getHeader().getSequenceDictionary();
        let (regions, unmapped) = if args.values("intervals").is_empty() && args.values("exclude-intervals").is_empty() {
            (Vec::new(), false)
        } else {
            // GATK parses bounds against the best dictionary, then looks up
            // contig numbers in the header of the actual read source.
            let mut dictionary = SAMSequenceDictionary::new();
            let best = if let Some(master) = &master {
                master
            } else if let Some(reference) = &ref_dict {
                for (name, length) in reference {
                    dictionary.addSequence(SAMSequenceRecord::new(name, *length)
                        .map_err(|e| Failure(2, e.to_string()))?)
                        .map_err(|e| Failure(2, e.to_string()))?;
                }
                &dictionary
            } else {
                reads
            };
            let (intervals, unmapped) = self.intervals.take().expect("bound intervals")
                .resolve(args, best).inspect_err(|e| {
                    ToolUsage::DownsampleByDuplicateSet.print_read_interval_error_usage(args, e)
                })?;
            let mut regions = intervals.iter().map(|region| QueryInterval::new(
                reads.getSequenceIndex(region.getContig()), region.getStart(), region.getEnd(),
            ).map_err(|e| Failure(2, e.to_string()))).collect::<HtsResult<Vec<_>>>()?;
            (QueryInterval::optimizeIntervals(&mut regions), unmapped)
        };
        if (master.is_some() || ref_dict.is_some())
            && args.get("disable-sequence-dictionary-validation") != Some("true")
        {
            InputHeaders::validate_read_headers(master.as_ref(), ref_dict, reads, source.has_cram)?;
        }
        if !(self.secondsBetweenProgressUpdates > 0.0) {
            return Err(exception("java.lang.IllegalArgumentException", "secondsBetweenUpdates must be > 0.0"));
        }
        source.setTraversalBounds(&regions, unmapped)?;
        if !unmapped && regions.len() <= 1 {
            source.prepare_sam_input(args);
        }
        // A failed traversal closes the writer without emitting the unfinished family.
        let mut state = (self, start(source.getHeader())?);
        let traversal = checkResolvedInstances(args).and_then(|()|
            source.traverse_owned(&regions, unmapped, &mut filters, &mut state,
                |(walker, output), read| walker.apply(read, |set| apply(output, set))));
        let (walker, mut output) = state;
        let result = traversal.and_then(|total| {
            report_filter_counts(args, &filters, total);
            walker.processLastReadSet(|set| apply(&mut output, set))
        });
        let closed = close(&mut output);
        result.and(closed)
    }

    fn apply(
        &mut self,
        read: SAMRecord,
        process: impl FnOnce(ReadsWithSameUMI) -> HtsResult<()>,
    ) -> HtsResult<()> {
        let Some(current) = self.currentReadsWithSameUMI.as_mut() else {
            self.currentReadsWithSameUMI = Some(ReadsWithSameUMI::new(read)?);
            return Ok(());
        };
        let tag = MoleculeID::tag(&read)?;
        let (number, strand) = MoleculeID::splitTag(&tag)?;
        if number < current.getMoleculeNumber() {
            return Err(Failure(2, "The input bam must be sorted by the molecule ID (MI) tag.".into()));
        }
        if number == current.getMoleculeNumber() {
            let counts = strand.map(MoleculeID::strandCounts);
            return current.addReadWithCounts(read, number, counts);
        }

        // An invalid strand on the next family's first read is reported
        // only after the previous family has been rejected or processed.
        let completed = self.currentReadsWithSameUMI.take().expect("active molecule");
        if !self.rejectSet(&completed)? {
            process(completed)?;
        }
        let moleculeID = MoleculeID::fromSplit(number, strand)?;
        self.currentReadsWithSameUMI = Some(ReadsWithSameUMI::init(read, moleculeID)?);
        Ok(())
    }

    fn rejectSet(&self, set: &ReadsWithSameUMI) -> HtsResult<bool> {
        let reads = set.getReads();
        let (a, b) = set.countStrands()?;
        Ok(a.min(b) < self.minimumRequiredReadsPerStrand
            || reads.len() % 2 == 1
            || reads.len() < self.minimumRequiredReadsPerUMI)
    }

    fn processLastReadSet(
        self,
        process: impl FnOnce(ReadsWithSameUMI) -> HtsResult<()>,
    ) -> HtsResult<()> {
        // In 4.7.0.0 the last set bypasses rejectSet. An empty traversal
        // fails at the getReads() call, after output creation.
        let last = self.currentReadsWithSameUMI.ok_or_else(|| exception(
            "java.lang.NullPointerException",
            r#"Cannot invoke "org.broadinstitute.hellbender.tools.walkers.consensus.ReadsWithSameUMI.getReads()" because "this.currentReadsWithSameUMI" is null"#,
        ))?;
        if !last.isEmpty() {
            process(last)?;
        }
        Ok(())
    }
}
