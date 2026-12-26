//! SVFeaturesHeader.java. Text depth files do not contain a dictionary.
#![allow(non_snake_case)]
use ruhtsjdk::htsjdk::samtools::SAMSequenceDictionary;
use std::{collections::HashMap, sync::OnceLock};

pub struct SVFeaturesHeader {
    className: String,
    version: String,
    dictionary: Option<SAMSequenceDictionary>,
    sampleNames: Vec<String>,
    sampleNameMap: OnceLock<HashMap<String, usize>>,
}

impl SVFeaturesHeader {
    pub fn new(
        className: &str,
        version: &str,
        dictionary: Option<SAMSequenceDictionary>,
        sampleNames: Vec<String>,
    ) -> Self {
        Self {
            className: className.into(),
            version: version.into(),
            dictionary,
            sampleNames,
            sampleNameMap: OnceLock::new(),
        }
    }
    pub fn getClassName(&self) -> &str {
        &self.className
    }
    pub fn getVersion(&self) -> &str {
        &self.version
    }
    pub fn getDictionary(&self) -> Option<&SAMSequenceDictionary> {
        self.dictionary.as_ref()
    }
    pub fn getSampleNames(&self) -> &[String] {
        &self.sampleNames
    }
    pub fn getSampleIndex(&self, name: &str) -> Option<usize> {
        self.sampleNameMap
            .get_or_init(|| {
                self.sampleNames
                    .iter()
                    .cloned()
                    .enumerate()
                    .map(|(i, name)| (name, i))
                    .collect()
            })
            .get(name)
            .copied()
    }
}
