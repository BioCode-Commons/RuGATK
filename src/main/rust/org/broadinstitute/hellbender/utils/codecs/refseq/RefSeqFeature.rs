use super::RefSeqTranscript;
use crate::{
    failure::{Failure, HtsResult},
    simple_interval::{Locatable, SimpleInterval},
};
use std::fmt;

/// A fully decoded record. The codec validates all fields before publishing
/// the feature, so unfinished or zero-length coding intervals cannot escape.
pub struct RefSeqFeature {
    pub(super) transcript_id: String,
    pub(super) strand: i32,
    pub(super) transcript_interval: SimpleInterval,
    pub(super) transcript_coding_interval: SimpleInterval,
    pub(super) exons: Vec<SimpleInterval>,
    pub(super) gene_name: String,
    pub(super) exon_frames: Vec<i32>,
}
impl RefSeqTranscript for RefSeqFeature {
    fn getTranscriptId(&self) -> &str {
        &self.transcript_id
    }
    fn getStrand(&self) -> i32 {
        self.strand
    }
    fn getLocation(&self) -> &SimpleInterval {
        &self.transcript_interval
    }
    fn getCodingLocation(&self) -> &SimpleInterval {
        &self.transcript_coding_interval
    }
    fn getGeneName(&self) -> &str {
        &self.gene_name
    }
    fn getExons(&self) -> &[SimpleInterval] {
        &self.exons
    }
}
impl Locatable for RefSeqFeature {
    fn getContig(&self) -> Option<&str> {
        Some(self.getLocation().getContig())
    }
    fn getStart(&self) -> i32 {
        self.getLocation().getStart()
    }
    fn getEnd(&self) -> i32 {
        self.getLocation().getEnd()
    }
    fn contains(&self, other: &SimpleInterval) -> bool {
        self.contains(other)
    }
}
impl RefSeqFeature {
    pub fn getNumExons(&self) -> usize {
        self.exons.len()
    }
    pub fn getExonLocation(&self, n: i32) -> HtsResult<&SimpleInterval> {
        self.exons.get(n as usize).ok_or_else(||Failure(3,format!("org.broadinstitute.hellbender.exceptions.GATKException: Index out-of-bounds. RefSeqTranscript has {} exons; requested: {n}",self.getNumExons())))
    }
    pub fn getTranscriptUniqueGeneName(&self) -> String {
        format!("{}({})", self.getGeneName(), self.getTranscriptId())
    }
    pub fn getTotalExonLength(&self) -> i32 {
        let length = |e: &SimpleInterval| e.getEnd().wrapping_sub(e.getStart()).wrapping_add(1);
        if self.exons.is_empty() {
            length(self.getLocation())
        } else {
            self.exons.iter().map(length).fold(0, i32::wrapping_add)
        }
    }
    /// Upstream contains means overlap with *any* exon when exons exist.
    pub fn contains(&self, that: &dyn Locatable) -> bool {
        if self.exons.is_empty() {
            return self.getLocation().contains(Some(that));
        }
        self.exons.iter().any(|exon| exon.overlaps(Some(that)))
    }
}
impl fmt::Display for RefSeqFeature {
    fn fmt(&self, f: &mut fmt::Formatter<'_>) -> fmt::Result {
        let tx = self.getLocation();
        let coding = self.getCodingLocation();
        write!(
            f,
            "000\t{}\t{}\t{}\t{}\t{}\t{}\t{}\t{}\t",
            self.transcript_id,
            tx.getContig(),
            if self.strand == 1 { '+' } else { '-' },
            tx.getStart() - 1,
            tx.getEnd(),
            coding.getStart() - 1,
            coding.getEnd(),
            self.getNumExons()
        )?;
        for exon in &self.exons {
            write!(f, "{},", exon.getStart() - 1)?
        }
        f.write_str("\t")?;
        for exon in &self.exons {
            write!(f, "{},", exon.getEnd())?
        }
        write!(f, "\t0\t{}\tcmpl\tcmpl\t", self.gene_name)?;
        for frame in &self.exon_frames {
            write!(f, "{frame},")?
        }
        Ok(())
    }
}
