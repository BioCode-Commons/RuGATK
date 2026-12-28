//! DuplicateSetWalker.java. A molecular family spans consecutive reads with
//! the same numeric MI prefix, irrespective of strand.
#![allow(non_snake_case)]
use crate::{
    failure::{Failure, HtsResult},
    molecule_id::MoleculeID,
    apply_bqsr_unique_arguments::integer,
    queryname_sam::exception,
    read_walker_native::sam::{resolveReadFiltersWithStringency, traverse_with_dictionary, ResolvedReadFilters},
    reads_with_same_umi::ReadsWithSameUMI,
};
use ruhtsjdk::htsjdk::samtools::{SAMFileHeader, SAMRecord};
use rupicard_barclay::argparser::command_line_argument_parser::ParsedArguments;
use rupicard_jdk::java::lang::{double::parseDouble, j_str::JStr};

pub(crate) const MIN_REQUIRED_READS_NAME: &str = "min-reads";
pub(crate) const MIN_REQUIRED_READS_PER_STRAND_NAME: &str = "min-per-strand-reads";

pub(crate) struct DuplicateSetWalker {
    minimumRequiredReadsPerUMI: usize,
    minimumRequiredReadsPerStrand: usize,
    secondsBetweenProgressUpdates: f64,
    currentReadsWithSameUMI: Option<ReadsWithSameUMI>,
}

impl DuplicateSetWalker {
    pub(crate) fn new(args: &ParsedArguments<'_>) -> HtsResult<(Self, ResolvedReadFilters)> {
        let minimum = |name, default| -> HtsResult<usize> {
            let Some(raw) = args.get(name) else { return Ok(default) };
            if raw == "null" {
                return Err(Failure(1, format!("Illegal argument value: Argument '{name}' is not a nullable argument type.")));
            }
            let value = integer(name, raw)?;
            usize::try_from(value).map_err(|_| Failure(1, format!(
                "Argument {name} has a bad value: {value}. minimum allowed value 0")))
        };
        let walker = Self {
            minimumRequiredReadsPerUMI: minimum(MIN_REQUIRED_READS_NAME, 1)?,
            minimumRequiredReadsPerStrand: minimum(MIN_REQUIRED_READS_PER_STRAND_NAME, 0)?,
            secondsBetweenProgressUpdates: match args.get("seconds-between-progress-updates") {
                None => 10.0,
                Some("null") => return Err(Failure(1, concat!(
                    "Illegal argument value: Argument 'seconds-between-progress-updates/",
                    "seconds-between-progress-updates' is not a nullable argument type.",
                ).into())),
                Some(raw) => parseDouble(&JStr::from(raw)).map_err(|_| Failure(1, format!(
                    "Argument seconds-between-progress-updates has a bad value: {raw}. Failure constructing 'Double' from the string '{raw}'."
                )))?,
            },
            currentReadsWithSameUMI: None,
        };
        // GATKTool binds even the VCF and cloud-only parameters on a local
        // read traversal. They contribute to @PG but do not change a BAM.
        minimum("max-variants-per-shard", 0)?;
        for (key, short) in [
            ("cloud-prefetch-buffer", "CPB"),
            ("cloud-index-prefetch-buffer", "CIPB"),
            ("gcs-max-retries", "gcs-retries"),
        ] {
            if let Some(raw) = args.get(key) {
                if raw == "null" {
                    return Err(Failure(1, format!(
                        "Illegal argument value: Argument '{short}/{key}' is not a nullable argument type."
                    )));
                }
                integer(key, raw)?;
            }
        }
        // A literal null clears a required input collection before plugin
        // resolution. A tagged null or a list-file entry is a path.
        let nulls = args.occurrences().filter(|item| *item == ("input", Some("null"))).count();
        if nulls != 0 && nulls > args.values("input").iter().zip(args.tags("input"))
            .filter(|(path, tag)| path.as_str() == "null" && tag.is_some()).count()
        {
            return Err(Failure(1, "Non \"null\" value must be provided for 'I/input'".into()));
        }
        let stringency = args.get("read-validation-stringency").filter(|v| *v != "null");
        let (filters, ()) = resolveReadFiltersWithStringency(
            args, Self::getDefaultReadFilters(), 10, None, stringency, || {
                for name in ["output", "input"] {
                    if args.get(name).is_none() {
                        return Err(Failure(1, format!(
                            "Argument {name} was missing: Argument '{name}' is required"
                        )));
                    }
                }
                Ok(())
            },
        )?;
        Ok((walker, filters))
    }

    fn getDefaultReadFilters() -> &'static [&'static str] {
        &[
            "WellformedReadFilter",
            "MappingQualityAvailableReadFilter",
            "MappedReadFilter",
            "NotSecondaryAlignmentReadFilter",
            "PassesVendorQualityCheckReadFilter",
            "NonZeroReferenceLengthAlignmentReadFilter",
        ]
    }

    pub(crate) fn traverse<T>(
        self,
        args: &ParsedArguments<'_>,
        resolved: ResolvedReadFilters,
        start: impl FnOnce(&SAMFileHeader) -> HtsResult<T>,
        apply: impl Fn(&mut T, ReadsWithSameUMI) -> HtsResult<()> + Copy,
        close: impl FnOnce(&mut T) -> HtsResult<()>,
    ) -> HtsResult<()> {
        // ReadWalker invokes its close hook even on traversal failure. Keep the
        // writer until success is known, so a partial family is never flushed.
        let mut state = None;
        let traversal = traverse_with_dictionary(
            args,
            resolved.predicates(args)?,
            self.secondsBetweenProgressUpdates,
            |header| Ok(state.insert((self, start(header)?))),
            |pair, read| {
                let (walker, output) = &mut **pair;
                walker.apply(read, |set| apply(output, set))
            },
            |_| Ok(()),
        );
        let Some((walker, mut output)) = state else { return traversal };
        let result = traversal.and_then(|_| walker.processLastReadSet(|set| apply(&mut output, set)));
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
