//! Native input preparation for DetermineGermlineContigPloidy. The Python
//! inference engine is not invoked here.
#![allow(non_snake_case)]
use crate::{
    copy_number_argument_validation_utils::illegalArgument,
    copy_number_sample_metadata::SampleMetadata,
    coverage_per_contig::CoveragePerContig,
    coverage_per_contig_collection::CoveragePerContigCollection,
    failure::HtsResult,
    gatk_tool_native::sequences,
    locatable_metadata::LocatableMetadata,
    sequence_dictionary_utils::{compareDictionaries, SequenceDictionaryCompatibility},
    simple_count_collection::SimpleCountCollection,
    simple_interval::SimpleInterval,
    simple_interval_collection::SimpleIntervalCollection,
    variant_walker::native::user,
};
use std::{
    collections::{HashMap, HashSet},
    path::{Path, PathBuf},
};

#[derive(Clone, Copy, Debug, Eq, PartialEq)]
pub enum RunMode {
    COHORT,
    CASE,
}

pub const INPUT_MODEL_INTERVAL_FILE: &str = "interval_list.tsv";
pub const CONTIG_PLOIDY_PRIORS_FILE_LONG_NAME: &str = "contig-ploidy-priors";

pub struct DetermineGermlineContigPloidy {
    inputReadCountPaths: Vec<PathBuf>,
    specifiedIntervals: SimpleIntervalCollection,
}

impl DetermineGermlineContigPloidy {
    pub fn new(
        inputReadCountPaths: Vec<PathBuf>,
        specifiedIntervals: SimpleIntervalCollection,
    ) -> HtsResult<Self> {
        if inputReadCountPaths.is_empty() {
            return Err(illegalArgument(
                "The collection is empty: collection must not be null or empty.",
            ));
        }
        if inputReadCountPaths.iter().collect::<HashSet<_>>().len() != inputReadCountPaths.len() {
            return Err(illegalArgument(
                "List of input read-count files cannot contain duplicates.",
            ));
        }
        Ok(Self {
            inputReadCountPaths,
            specifiedIntervals,
        })
    }

    /// Explicit intervals have already been resolved against the first sample's dictionary.
    pub fn setModeAndResolveIntervals(
        paths: Vec<PathBuf>,
        inputModelDir: Option<&Path>,
        priors: Option<&Path>,
        intervals: Option<Vec<SimpleInterval>>,
    ) -> HtsResult<(RunMode, Self)> {
        let (mode, specified) = if let Some(model) = inputModelDir {
            if priors.is_some() {
                return Err(user("Bad input: Invalid combination of inputs: Running in case mode, but contig-ploidy priors were provided."));
            }
            if intervals.is_some() {
                return Err(user("Bad input: Invalid combination of inputs: Running in CASE mode, but intervals were provided."));
            }
            let file = model.join(INPUT_MODEL_INTERVAL_FILE);
            if !file.exists() {
                let abs = std::env::current_dir().map_err(user)?.join(file);
                return Err(user(format!(
                    "Couldn't read file {}. Error was: The input file does not exist.",
                    abs.display()
                )));
            }
            (RunMode::CASE, SimpleIntervalCollection::fromFile(&file)?)
        } else {
            if paths.len() < 2 {
                return Err(illegalArgument(
                    "At least two samples must be provided in COHORT mode.",
                ));
            }
            if priors.is_none() {
                return Err(user(
                    "Bad input: Contig-ploidy priors must be provided in cohort mode.",
                ));
            }
            let first = SimpleCountCollection::read(&paths[0])?;
            let intervals = intervals.unwrap_or_else(|| first.getIntervals().cloned().collect());
            (
                RunMode::COHORT,
                SimpleIntervalCollection::new(first.getMetadata(), intervals)?,
            )
        };
        Ok((mode, Self::new(paths, specified)?))
    }

    pub fn getSpecifiedIntervals(&self) -> &SimpleIntervalCollection {
        &self.specifiedIntervals
    }

    pub fn writeSamplesByCoveragePerContig(&self, file: &Path) -> HtsResult<()> {
        let metadata = self.specifiedIntervals.getMetadata();
        let master = sequences(metadata.getSequenceDictionary())?;
        let mut contigs = Vec::new();
        let mut distinct = HashSet::new();
        let mut subset = HashSet::with_capacity(self.specifiedIntervals.size());
        for interval in self.specifiedIntervals.getRecords() {
            if distinct.insert(interval.getContig()) {
                contigs.push(interval.getContig().to_owned());
            }
            subset.insert(interval.clone());
        }

        let mut rows = Vec::with_capacity(self.inputReadCountPaths.len());
        for path in &self.inputReadCountPaths {
            let counts = SimpleCountCollection::readAndSubset(path, Some(&subset))?;
            let current = sequences(counts.getMetadata().getSequenceDictionary())?;
            if compareDictionaries(&current, &master, true)
                != SequenceDictionaryCompatibility::IDENTICAL
            {
                eprintln!("WARN  DetermineGermlineContigPloidy - Sequence dictionary for read-count file {} does not match that in other read-count files.", path.display());
            }
            if counts.getRecords().len() != subset.len() {
                return Err(illegalArgument(format!(
                    "Intervals for read-count file {} do not contain all specified intervals.",
                    path.display()
                )));
            }
            let mut totals: HashMap<String, i32> = HashMap::with_capacity(contigs.len());
            for count in counts.getRecords() {
                // Java Collectors.summingInt wraps at signed 32-bit bounds.
                if let Some(total) = totals.get_mut(count.getContig()) {
                    *total = total.wrapping_add(count.getCount());
                } else {
                    totals.insert(count.getContig().to_owned(), count.getCount());
                }
            }
            rows.push(CoveragePerContig::new(
                counts.getSampleMetadata().getSampleName(),
                totals,
            )?);
        }
        CoveragePerContigCollection::new(metadata, rows, contigs)?.write(file)
    }
}
