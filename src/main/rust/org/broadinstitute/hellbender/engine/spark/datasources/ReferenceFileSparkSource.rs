//! Local FASTA branch of ReferenceFileSparkSource. Unlike the normalized
//! ReferenceContext cache, this interface preserves masking and IUPAC bytes.
#![allow(non_snake_case)]
use crate::{
    failure::{Failure, HtsResult},
    reference_spark_source::{readReferenceBases, ReferenceSparkSource},
    simple_interval::SimpleInterval,
    utils_reference_bases_native::ReferenceBases,
    variant_walker::native::user,
};
use ruhtsjdk::htsjdk::{
    io::{HtsPath, IOPath},
    samtools::{
        reference::{ReferenceSequenceFile, ReferenceSequenceFileFactory},
        SAMSequenceDictionary,
    },
};
use std::path::Path;

pub struct ReferenceFileSparkSource<'p> {
    referencePath: &'p Path,
}

impl<'p> ReferenceFileSparkSource<'p> {
    pub fn new(spec: &'p HtsPath) -> HtsResult<Self> {
        let referencePath = spec.toPath().map_err(crate::gatk_path::inputPathFailure)?;
        if !referencePath.exists() {
            return Err(user(format!(
                "The specified fasta file ({}) does not exist.",
                spec.getRawInputString()
            )));
        }
        Ok(Self { referencePath })
    }

    pub fn getReferencePath(&self) -> &'p Path {
        self.referencePath
    }

    /// LinkedHashMap order is FASTA order, including replacement in place for
    /// a repeated name. This order also determines serialized hopscotch layout.
    pub fn getAllReferenceBases(&self) -> HtsResult<Vec<(String, ReferenceBases<'static>)>> {
        self.withReference(|file| {
            let mut records: Vec<(String, ReferenceBases<'static>)> = Vec::new();
            let mut indices = std::collections::HashMap::<String, usize>::new();
            while let Some(sequence) = file.nextSequence().map_err(|e| Failure(3, e.toString()))? {
                let name = sequence.getName().to_owned();
                let interval = SimpleInterval::new(Some(&name), 1, sequence.getBases().len() as i32)
                    .map_err(|e| Failure(3, e.to_string()))?;
                let bases = ReferenceBases::withInterval(sequence, std::borrow::Cow::Owned(interval))?;
                if let Some(&index) = indices.get(&name) {
                    records[index].1 = bases;
                } else {
                    indices.insert(name.clone(), records.len());
                    records.push((name, bases));
                }
            }
            Ok(records)
        })
    }

    fn withReference<T>(
        &self,
        read: impl FnOnce(&mut dyn ReferenceSequenceFile) -> HtsResult<T>,
    ) -> HtsResult<T> {
        let mut source = ReferenceSequenceFileFactory::getReferenceSequenceFile(self.getReferencePath())
            .map_err(|error| Failure(3, error.toString()))?;
        let result = read(source.as_mut());
        let closed = source.close();
        let value = result?;
        closed.map_err(|error| Failure(3, format!("java.io.IOException: {error}")))?;
        Ok(value)
    }
}

impl ReferenceSparkSource for ReferenceFileSparkSource<'_> {
    fn getReferenceBases<'i>(&self, interval: &'i SimpleInterval) -> HtsResult<ReferenceBases<'i>> {
        self.withReference(|file| {
            readReferenceBases(file, interval, || {
                user(format!("Unable to fetch reference bases for {interval}"))
            })
        })
    }

    fn getReferenceSequenceDictionary(
        &self,
        _optReadSequenceDictionaryToMatch: Option<&SAMSequenceDictionary>,
    ) -> HtsResult<Option<SAMSequenceDictionary>> {
        self.withReference(|file| Ok(file.getSequenceDictionary().cloned()))
    }
}
