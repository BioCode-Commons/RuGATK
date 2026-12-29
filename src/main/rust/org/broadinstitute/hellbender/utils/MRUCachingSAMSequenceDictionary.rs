//! One-entry cache for repeated lookups in a borrowed sequence dictionary.
#![allow(non_snake_case)]

use crate::failure::Failure;
use ruhtsjdk::htsjdk::samtools::{SAMSequenceDictionary, SAMSequenceRecord};

/// Select the name or integer overload of getSequence and isCached.
#[derive(Clone, Copy)]
pub enum SequenceKey<'a> {
    Contig(&'a str),
    Index(i32),
    NullContig,
}

impl<'a> From<&'a str> for SequenceKey<'a> {
    fn from(value: &'a str) -> Self {
        Self::Contig(value)
    }
}

impl<'a> From<Option<&'a str>> for SequenceKey<'a> {
    fn from(value: Option<&'a str>) -> Self {
        value.map_or(Self::NullContig, Self::Contig)
    }
}

impl From<i32> for SequenceKey<'_> {
    fn from(value: i32) -> Self {
        Self::Index(value)
    }
}

pub struct MRUCachingSAMSequenceDictionary<'dict> {
    dict: &'dict SAMSequenceDictionary,
    lastSSR: Option<&'dict SAMSequenceRecord>,
    lastContig: Option<&'dict str>,
    lastIndex: i32,
}

impl<'dict> MRUCachingSAMSequenceDictionary<'dict> {
    pub fn new(dict: impl Into<Option<&'dict SAMSequenceDictionary>>) -> Result<Self, Failure> {
        // Upstream nonNull checks the boxed result of (dict == null). A null
        // dictionary therefore fails at isEmpty(), before the size check.
        let dict = dict.into().ok_or_else(|| Failure(
            3,
            r#"java.lang.NullPointerException: Cannot invoke "htsjdk.samtools.SAMSequenceDictionary.isEmpty()" because "dict" is null"#.into(),
        ))?;
        if dict.isEmpty() {
            return Err(Failure(
                3,
                "java.lang.IllegalArgumentException: Dictionary cannot have size zero".into(),
            ));
        }
        // These two keys hit even before the first record has been fetched.
        Ok(Self {
            dict,
            lastSSR: None,
            lastContig: Some(""),
            lastIndex: -1,
        })
    }

    pub fn getDictionary(&self) -> &'dict SAMSequenceDictionary {
        self.dict
    }

    pub fn hasContig<'a>(&self, contig: impl Into<Option<&'a str>>) -> Result<bool, Failure> {
        let contig = contig.into();
        // Existence checks never populate the cache.
        Ok(self.isCached(contig)? || self.dict.getSequence(contig).is_some())
    }

    pub fn getSequence<'a>(
        &mut self,
        key: impl Into<SequenceKey<'a>>,
    ) -> Result<Option<&'dict SAMSequenceRecord>, Failure> {
        let key = key.into();
        if !self.isCached(key)? {
            self.updateCache(key)?;
        }
        Ok(self.lastSSR)
    }

    pub fn getSequenceIndex<'a>(
        &mut self,
        contig: impl Into<Option<&'a str>>,
    ) -> Result<i32, Failure> {
        let contig: Option<&'a str> = contig.into();
        let key = SequenceKey::from(contig);
        if !self.isCached(key)? {
            self.updateCache(key)?;
        }
        Ok(self.lastIndex)
    }

    pub fn isCached<'a>(&self, key: impl Into<SequenceKey<'a>>) -> Result<bool, Failure> {
        match key.into() {
            SequenceKey::Index(index) => Ok(index == self.lastIndex),
            SequenceKey::Contig(contig) => Ok(Some(contig) == self.lastContig),
            SequenceKey::NullContig => Err(null_contig()),
        }
    }

    fn updateCache(&mut self, key: SequenceKey<'_>) -> Result<(), Failure> {
        let (record, name, index) = match key {
            SequenceKey::Contig(name) => (self.dict.getSequence(name), name, -1),
            SequenceKey::Index(i) => (self.dict.getSequenceByIndex(i), "null", i),
            SequenceKey::NullContig => return Err(null_contig()),
        };
        let record = record.ok_or_else(|| Failure(3, format!(
            "org.broadinstitute.hellbender.exceptions.GATKException: BUG: requested unknown contig={name} index={index}"
        )))?;
        // Cache the dictionary's canonical name even when an alias matched.
        // Failed lookups leave all three fields unchanged.
        self.lastSSR = Some(record);
        self.lastContig = record.getSequenceName();
        self.lastIndex = record.getSequenceIndex();
        Ok(())
    }

    pub fn cached_record(&self) -> Option<(&'dict SAMSequenceRecord, i32)> {
        self.lastSSR.map(|record| (record, self.lastIndex))
    }
}

#[cold]
fn null_contig() -> Failure {
    Failure(
        3,
        r#"java.lang.NullPointerException: Cannot invoke "String.equals(Object)" because "contig" is null"#.into(),
    )
}
