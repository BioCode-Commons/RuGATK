//! Read the tables emitted by LearnReadOrientationModel in their native TSV form.
#![allow(non_snake_case)]
use crate::{
    artifact_prior::{ArtifactPrior, COLUMNS},
    artifact_state::ArtifactState,
    f1r2_filter_constants::{NUM_KMERS, NUM_STATES, REFERENCE_CONTEXT_SIZE},
    failure::HtsResult,
    queryname_sam::exception,
    table_reader_native::TableReader,
    variant_walker::native::user,
    variant_walker_base_native::internal,
};
use ruhtsjdk::htsjdk::samtools::util::SequenceUtil;
use rupicard_jdk::java::lang::{double, integer::parseInt, j_str::JStr};
use std::{collections::HashMap, path::Path};

pub struct ArtifactPriorCollection {
    sample: Option<String>,
    map: HashMap<String, ArtifactPrior>,
}

impl ArtifactPriorCollection {
    pub fn getSample(&self) -> Option<&str> {
        self.sample.as_deref()
    }
    pub fn get(&self, refContext: &str) -> Option<&ArtifactPrior> {
        self.map.get(refContext)
    }
    pub fn getNumUniqueContexts(&self) -> usize {
        self.map.values().filter(|p| p.getNumExamples() > 0).count() / 2
    }
    pub fn readArtifactPriors(input: &Path) -> HtsResult<Self> {
        let mut reader = TableReader::new(input)?;
        let priors = reader.toList(|row| {
            let context = row.get(COLUMNS[0])?.to_owned();
            let numberError = |v: &str| {
                exception(
                    "java.lang.NumberFormatException",
                    format!("For input string: \"{v}\""),
                )
            };
            let mut pi = [0.; NUM_STATES];
            for (i, p) in pi.iter_mut().enumerate() {
                let v = row.get(COLUMNS[2 + i])?;
                *p = double::parseDouble(&JStr::from(v)).map_err(|_| numberError(v))?;
            }
            let integer = |index: usize| {
                let v = row.get(COLUMNS[index])?;
                parseInt(&JStr::from(v)).map_err(|_| numberError(v))
            };
            Ok(ArtifactPrior::new(
                context,
                pi,
                integer(2 + NUM_STATES)?,
                integer(3 + NUM_STATES)?,
            ))
        })?;
        if priors.len() != NUM_KMERS {
            eprintln!("Reading from a prior table that was not created by ArtifactPriorCollection::writeArtifactPriors");
        }
        let sample = reader.getMetadata("SAMPLE").map(str::to_owned);
        let mut map = HashMap::with_capacity(NUM_KMERS);
        // readArtifactPriors uses only the first row for each canonical kmer.
        // Rebuild its complement even when a reverse row was present on disk.
        for bases in
            SequenceUtil::generateAllKmers(REFERENCE_CONTEXT_SIZE as i32).map_err(internal)?
        {
            let key = String::from_utf8(bases).map_err(internal)?;
            if map.contains_key(&key) {
                continue;
            }
            let rc = SequenceUtil::reverseComplement(&key);
            let (key, rc) = if key < rc { (key, rc) } else { (rc, key) };
            let prior=priors.iter().find(|p|p.getReferenceContext()==key).ok_or_else(||
                user(format!("Bad input: ArtifactPrior object isn't present for reference context {key}in file {}",input.display())))?;
            let reverse =
                ArtifactState::getStates().map(|s| prior.getPi()[s.getRevCompState().ordinal()]);
            map.insert(
                rc.clone(),
                ArtifactPrior::new(
                    rc,
                    reverse,
                    prior.getNumExamples(),
                    prior.getNumAltExamples(),
                ),
            );
            map.insert(key, prior.clone());
        }
        Ok(Self { sample, map })
    }
}
