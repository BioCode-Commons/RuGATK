//! The gene/transcript summary in GATK 4.7.0.0 GtfInfo.java.
#![allow(non_snake_case)]
use ruhtsjdk::htsjdk::samtools::util::Interval;

#[derive(Clone, Copy, Debug, PartialEq, Eq)]
pub enum Type {
    GENE,
    TRANSCRIPT,
}

pub struct GtfInfo {
    interval: Interval,
    kind: Type,
    geneName: Option<String>,
}

impl GtfInfo {
    pub fn new(interval: Interval, kind: Type, geneName: Option<String>) -> Self {
        Self {
            interval,
            kind,
            geneName,
        }
    }
    pub fn getType(&self) -> Type {
        self.kind
    }
    pub fn getGeneName(&self) -> Option<&str> {
        self.geneName.as_deref()
    }
    pub fn getInterval(&self) -> &Interval {
        &self.interval
    }
    pub fn getStart(&self) -> i32 {
        self.interval.getStart()
    }
    pub fn getEnd(&self) -> i32 {
        self.interval.getEnd()
    }
    pub fn toString(&self) -> String {
        format!(
            "GtfInfo{{ type = {:?} geneName = {}interval = {}",
            self.kind,
            self.getGeneName().unwrap_or("null"),
            self.interval.toString()
        )
    }
}
