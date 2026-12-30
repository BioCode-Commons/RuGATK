//! Reference contigs and cumulative length associated with one NCBI taxon.
#![allow(non_snake_case)]
use rupicard_jdk::java::{lang::j_str::JStr, util::hash_map::ComparableHashMap};
pub struct PSPathogenReferenceTaxonProperties {
    name: Option<String>,
    rank: Option<String>,
    parentTaxId: i32,
    length: i64,
    accessions: ComparableHashMap<Option<JStr>, i64>,
}
impl Default for PSPathogenReferenceTaxonProperties {
    fn default() -> Self {
        Self::new(None)
    }
}
impl PSPathogenReferenceTaxonProperties {
    pub fn new(name: Option<String>) -> Self {
        Self {
            name,
            rank: None,
            parentTaxId: 0,
            length: 0,
            accessions: ComparableHashMap::withCapacity(2).unwrap(),
        }
    }
    pub fn addAccession(&mut self, name: &str, length: i64) {
        self.accessions.put(Some(JStr::from(name)), length);
        self.length = self.length.wrapping_add(length);
    }
    pub fn hasAccession(&self, name: &str) -> bool {
        self.accessions.containsKey(&Some(JStr::from(name)))
    }
    pub fn getAccessionLength(&self, name: &str) -> i64 {
        self.accessions
            .get(&Some(JStr::from(name)))
            .copied()
            .unwrap_or(0)
    }
    pub fn setName(&mut self, name: Option<String>) {
        self.name = name;
    }
    pub fn setRank(&mut self, rank: Option<String>) {
        self.rank = rank;
    }
    pub fn setParent(&mut self, parent: i32) {
        self.parentTaxId = parent;
    }
    pub fn getName(&self) -> Option<&str> {
        self.name.as_deref()
    }
    pub fn getRank(&self) -> Option<&str> {
        self.rank.as_deref()
    }
    pub fn getParent(&self) -> i32 {
        self.parentTaxId
    }
    pub fn getAccessions(&self) -> Vec<String> {
        self.accessions
            .keySet()
            .map(|k| k.as_ref().expect("nonnull accession").to_string_lossy())
            .collect()
    }
    pub fn getTotalLength(&self) -> i64 {
        self.length
    }
}
