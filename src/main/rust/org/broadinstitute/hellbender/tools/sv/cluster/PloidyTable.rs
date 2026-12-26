//! Local PloidyTable and per-sample PloidyRecord, following the input columns.
#![allow(non_snake_case)]
use crate::{
    failure::HtsResult,
    sv_call_record_utils::{argument, state},
    sv_stratification_engine::gatk,
    variant_walker::native::user,
};
use ruhtsjdk::htsjdk::io::{HtsPath, IOPath};
use std::{
    collections::HashMap,
    fs::File,
    io::{BufRead, BufReader},
};

struct PloidyRecord {
    sample: String,
    ploidyMap: HashMap<String, i32>,
}
impl PloidyRecord {
    fn getPloidy(&self, contig: &str) -> HtsResult<i32> {
        self.ploidyMap.get(contig).copied().ok_or_else(|| {
            argument(format!(
                "No ploidy entry for sample {} at contig {contig}",
                self.sample
            ))
        })
    }
}
pub(crate) struct PloidyTable {
    samplePloidyMap: HashMap<String, PloidyRecord>,
}
impl PloidyTable {
    pub(crate) fn new(path: &str) -> HtsResult<Self> {
        let io = |e: std::io::Error| {
            let mut error = gatk("IO error while reading ploidy table");
            if e.kind() == std::io::ErrorKind::NotFound {
                error.1.push_str(&format!(
                    "\nCaused by: java.nio.file.NoSuchFileException: {path}"
                ));
            }
            error
        };
        let input = HtsPath::new(path).map_err(user)?;
        let file = File::open(input.toPath().map_err(user)?).map_err(io)?;
        let mut columns: Option<Vec<String>> = None;
        let mut samplePloidyMap = HashMap::new();
        for (i, line) in BufReader::new(file).lines().enumerate() {
            let line = line.map_err(io)?;
            if line.starts_with('#') {
                continue;
            }
            let cols: Vec<_> = line.split('\t').collect();
            let bad = |detail: String| {
                user(format!(
                    "Bad input: format error in '{path}' at line {}: {detail}",
                    i + 1
                ))
            };
            let Some(names) = &columns else {
                columns = Some(cols.into_iter().map(str::to_owned).collect());
                continue;
            };
            if names.len() != cols.len() {
                return Err(bad(format!(
                    "Expected {} columns but found {}",
                    names.len(),
                    cols.len()
                )));
            }
            let sample = cols[0].to_owned();
            let mut ploidyMap = HashMap::with_capacity(cols.len() - 1);
            for (name, value) in names.iter().zip(cols).skip(1) {
                let ploidy = value
                    .parse::<i32>()
                    .map_err(|_| bad(format!("invalid integer: {value}")))?;
                ploidyMap.insert(name.clone(), ploidy);
            }
            let record = PloidyRecord {
                sample: sample.clone(),
                ploidyMap,
            };
            if samplePloidyMap.insert(sample.clone(), record).is_some() {
                return Err(state(format!("Duplicate key {sample}")));
            }
        }
        Ok(Self { samplePloidyMap })
    }
    pub(crate) fn get(&self, sample: &str, contig: &str) -> HtsResult<i32> {
        self.samplePloidyMap
            .get(sample)
            .ok_or_else(|| argument(format!("Sample {sample} not found in ploidy records")))?
            .getPloidy(contig)
    }
}
