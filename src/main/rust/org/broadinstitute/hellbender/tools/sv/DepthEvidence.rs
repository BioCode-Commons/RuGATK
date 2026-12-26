//! Read counts over a one-based closed interval in header sample order.
#![allow(non_snake_case)]
use crate::{
    failure::{Failure, HtsResult},
    sv_feature::SVFeature,
    sv_features_header::SVFeaturesHeader,
};
use ruhtsjdk::htsjdk::{samtools::util::Locatable, tribble::Feature};
use std::fmt::Write;

#[derive(Clone, Debug, Eq, PartialEq)]
pub struct DepthEvidence {
    contig: String,
    start: i32,
    end: i32,
    counts: Vec<i32>,
}

impl DepthEvidence {
    pub const BCI_VERSION: &'static str = "1.0";
    pub const MISSING_DATA: i32 = -1;
    pub fn new(contig: impl Into<String>, start: i32, end: i32, counts: Vec<i32>) -> Self {
        Self {
            contig: contig.into(),
            start,
            end,
            counts,
        }
    }
    pub fn getContig(&self) -> &str {
        &self.contig
    }
    pub fn getStart(&self) -> i32 {
        self.start
    }
    pub fn getEnd(&self) -> i32 {
        self.end
    }
    pub fn getCounts(&self) -> &[i32] {
        &self.counts
    }
    pub(crate) fn getCountsMut(&mut self) -> &mut [i32] {
        &mut self.counts
    }
    pub(crate) fn setEnd(&mut self, end: i32) {
        self.end = end;
    }
    pub(crate) fn setInterval(&mut self, contig: &str, start: i32, end: i32) {
        if self.contig != contig {
            contig.clone_into(&mut self.contig);
        }
        self.start = start;
        self.end = end;
    }
    pub(crate) fn clearCounts(&mut self) -> &mut Vec<i32> {
        self.counts.clear();
        &mut self.counts
    }
    pub(crate) fn setSingleCount(&mut self, contig: &str, start: i32, end: i32, count: i32) {
        self.setInterval(contig, start, end);
        self.clearCounts().push(count);
    }
    pub fn hashCode(&self) -> i32 {
        let add = |v: i32, w: i32| v.wrapping_mul(31).wrapping_add(w);
        let name = self.contig.encode_utf16().map(i32::from).fold(0, add);
        [
            name,
            self.start,
            self.end,
            self.counts.iter().copied().fold(1, add),
        ]
        .into_iter()
        .fold(1, add)
    }
    pub fn toString(&self) -> String {
        let mut s = format!("{}\t{}\t{}", self.contig, self.start, self.end);
        for count in &self.counts {
            let _ = write!(s, "\t{count}");
        }
        s
    }
}
impl Locatable for DepthEvidence {
    fn getContig(&self) -> Option<&str> {
        Some(&self.contig)
    }
    fn getStart(&self) -> i32 {
        self.start
    }
    fn getEnd(&self) -> i32 {
        self.end
    }
}
impl Feature for DepthEvidence {}
impl SVFeature for DepthEvidence {
    fn extractSamples(
        &self,
        sampleNames: &[String],
        header: Option<&SVFeaturesHeader>,
    ) -> HtsResult<Self> {
        let header = header.ok_or_else(|| Failure(2, "DepthEvidence feature source without a header.  We don't know which samples we have.".into()))?;
        let mut counts = Vec::with_capacity(sampleNames.len());
        for sample in sampleNames {
            counts.push(match header.getSampleIndex(sample) {
                None => Self::MISSING_DATA,
                Some(i) => *self.counts.get(i).ok_or_else(|| Failure(3, format!(
                    "java.lang.ArrayIndexOutOfBoundsException: Index {i} out of bounds for length {}", self.counts.len())))?,
            });
        }
        Ok(Self::new(&self.contig, self.start, self.end, counts))
    }
}
