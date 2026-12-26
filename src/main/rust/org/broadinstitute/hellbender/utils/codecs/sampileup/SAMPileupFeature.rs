//! SAMPileupFeature.java
#![allow(non_snake_case)]
use crate::sam_pileup_element::SAMPileupElement;
use ruhtsjdk::htsjdk::{samtools::{util::Locatable, SAMUtils}, tribble::Feature};
use std::io;

pub(crate) struct SAMPileupFeature {
    contig: String,
    position: i32,
    refBase: u8,
    pileupElements: Vec<SAMPileupElement>,
}

impl Locatable for SAMPileupFeature {
    fn getContig(&self) -> Option<&str> {
        Some(&self.contig)
    }

    fn getStart(&self) -> i32 {
        self.position
    }

    fn getEnd(&self) -> i32 {
        self.position
    }
}
impl Feature for SAMPileupFeature {}

impl SAMPileupFeature {
    pub(crate) fn new(
        contig: &str, position: i32, refBase: u8, pileupElements: Vec<SAMPileupElement>,
    ) -> Self {
        Self { contig: contig.to_owned(), position, refBase, pileupElements }
    }

    pub(crate) fn getRef(&self) -> u8 {
        self.refBase
    }

    pub(crate) fn size(&self) -> usize {
        self.pileupElements.len()
    }

    pub(crate) fn getBases(&self) -> impl Iterator<Item = u8> + '_ {
        self.pileupElements.iter().map(SAMPileupElement::getBase)
    }

    pub(crate) fn getBaseQuals(&self) -> impl Iterator<Item = u8> + '_ {
        self.pileupElements.iter().map(SAMPileupElement::getBaseQuality)
    }

    pub(crate) fn getBasesString(&self) -> String {
        self.getBases().map(char::from).collect()
    }

    pub(crate) fn getQualsString(&self) -> io::Result<String> {
        self.getBaseQuals().map(|q| {
            SAMUtils::phredToFastqScore(i32::from(q)).map_err(|e| io::Error::other(e.to_string()))
        }).collect()
    }

    pub(crate) fn getPileupString(&self) -> io::Result<String> {
        Ok(format!("{} {} {} {} {}", self.contig, self.position,
            char::from(self.getRef()), self.getBasesString(), self.getQualsString()?))
    }
}
