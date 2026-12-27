//! Transcript-local exon projection. An individual exon can contain at most
//! one feature of each coding kind. The same diagnostic is used for all three.
use super::{
    cds::GencodeGtfCDSFeature, start::GencodeGtfStartCodonFeature,
    stop::GencodeGtfStopCodonFeature, GencodeGtfFeature,
};
use crate::failure::{Failure, HtsResult};

pub(crate) struct GencodeGtfExonFeature {
    pub(crate) start: i32,
    pub(crate) end: i32,
    pub(crate) number: usize,
    cds: Option<GencodeGtfCDSFeature>,
    startCodon: Option<GencodeGtfStartCodonFeature>,
    stopCodon: Option<GencodeGtfStopCodonFeature>,
}
impl GencodeGtfExonFeature {
    pub(super) fn create(row: &GencodeGtfFeature, number: usize) -> Self {
        Self {
            start: row.pos.getStart(),
            end: row.pos.getEnd(),
            number,
            cds: None,
            startCodon: None,
            stopCodon: None,
        }
    }
    pub(super) fn getCds(&self) -> Option<&GencodeGtfCDSFeature> {
        self.cds.as_ref()
    }
    pub(super) fn getStartCodon(&self) -> Option<&GencodeGtfStartCodonFeature> {
        self.startCodon.as_ref()
    }
    pub(super) fn getStopCodon(&self) -> Option<&GencodeGtfStopCodonFeature> {
        self.stopCodon.as_ref()
    }

    fn set<T>(slot: &mut Option<T>, value: T) -> HtsResult<()> {
        if slot.is_some() {
            return Err(Failure(3,"java.lang.IllegalArgumentException: Attempting to set cds, but it already contains a value!".into()));
        }
        *slot = Some(value);
        Ok(())
    }
    pub(super) fn setCds(&mut self, cds: GencodeGtfCDSFeature) -> HtsResult<()> {
        Self::set(&mut self.cds, cds)
    }
    pub(super) fn setStartCodon(&mut self, codon: GencodeGtfStartCodonFeature) -> HtsResult<()> {
        Self::set(&mut self.startCodon, codon)
    }
    pub(super) fn setStopCodon(&mut self, codon: GencodeGtfStopCodonFeature) -> HtsResult<()> {
        Self::set(&mut self.stopCodon, codon)
    }
}
