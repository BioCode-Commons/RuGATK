//! Abundance, ambiguous read counts and normalization for a taxonomy node.
#![allow(non_snake_case, non_upper_case_globals)]
use crate::{failure::{Failure, HtsResult}, ps_tree::PSTree};
use rupicard_jdk::java::lang::double;
pub const DEFAULT_KINGDOM_ID: i32 = 0;
pub const outputHeader: &str = "kingdom\tscore\tscore_normalized\treads\tunambiguous\treference_length";

#[derive(Clone, Debug, Default)]
pub struct PSPathogenTaxonScore {
    selfScore: f64,
    descendentScore: f64,
    scoreNormalized: f64,
    totalReads: i32,
    unambiguousReads: i32,
    referenceLength: i64,
    kingdomTaxonId: i32,
}
fn argument(ok: bool, message: &str) -> HtsResult<()> {
    if ok { Ok(()) } else { Err(Failure(3, format!("java.lang.IllegalArgumentException: {message}"))) }
}
impl PSPathogenTaxonScore {
    pub fn new() -> Self { Self::default() }
    fn withLabel(&self, label: &str) -> String {
        format!("{}\t{}\t{}\t{}\t{}\t{}", label,
            double::toString(self.selfScore + self.descendentScore),
            double::toString(self.scoreNormalized), self.totalReads,
            self.unambiguousReads, self.referenceLength)
    }
    pub fn toString(&self) -> String { self.withLabel(&self.kingdomTaxonId.to_string()) }
    pub fn toStringWithTree(&self, tree: &PSTree) -> HtsResult<String> {
        Ok(self.withLabel(tree.getNameOf(self.kingdomTaxonId)?.unwrap_or("null")))
    }
    pub fn add(&self, other: Option<&Self>) -> HtsResult<Self> {
        let other = other.ok_or_else(|| Failure(3,
            "java.lang.IllegalArgumentException: Cannot add taxon score to null".into()))?;
        for (equal, message) in [
            (self.referenceLength == other.referenceLength, "Cannot add PSPathogenTaxonScores with different reference lengths."),
            (self.kingdomTaxonId == other.kingdomTaxonId, "Cannot add PSPathogenTaxonScores with different kingdoms."),
        ] {
            if !equal { return Err(Failure(3, format!("org.broadinstitute.hellbender.exceptions.GATKException: {message}"))); }
        }
        Ok(Self { selfScore: self.selfScore + other.selfScore,
            descendentScore: self.descendentScore + other.descendentScore,
            scoreNormalized: 0.0, totalReads: self.totalReads.wrapping_add(other.totalReads),
            unambiguousReads: self.unambiguousReads.wrapping_add(other.unambiguousReads),
            referenceLength: self.referenceLength, kingdomTaxonId: self.kingdomTaxonId })
    }
    pub fn getSelfScore(&self) -> f64 { self.selfScore }
    pub fn getDescendentScore(&self) -> f64 { self.descendentScore }
    pub fn getScoreNormalized(&self) -> f64 { self.scoreNormalized }
    pub fn getTotalReads(&self) -> i32 { self.totalReads }
    pub fn getUnambiguousReads(&self) -> i32 { self.unambiguousReads }
    pub fn getReferenceLength(&self) -> i64 { self.referenceLength }
    pub fn getKingdomTaxonId(&self) -> i32 { self.kingdomTaxonId }
    pub fn addSelfScore(&mut self, value: f64) -> HtsResult<()> {
        argument(value >= 0.0, "Taxon self score must be non-negative")?;
        self.selfScore += value; Ok(())
    }
    pub fn addDescendentScore(&mut self, value: f64) -> HtsResult<()> {
        argument(value >= 0.0, "Taxon descendent score must be non-negative")?;
        self.descendentScore += value; Ok(())
    }
    pub fn addScoreNormalized(&mut self, value: f64) -> HtsResult<()> {
        argument(value >= 0.0, "Taxon normalized score must be non-negative")?;
        self.scoreNormalized += value; Ok(())
    }
    pub fn addTotalReads(&mut self, value: i32) -> HtsResult<()> {
        argument(value >= 0, "Taxon read count must be non-negative")?;
        self.totalReads = self.totalReads.wrapping_add(value); Ok(())
    }
    pub fn addUnambiguousReads(&mut self, value: i32) -> HtsResult<()> {
        argument(value >= 0, "Taxon unambiguous read count must be non-negative")?;
        self.unambiguousReads = self.unambiguousReads.wrapping_add(value); Ok(())
    }
    pub fn setReferenceLength(&mut self, value: i64) -> HtsResult<()> {
        argument(value >= 0, "Taxon reference length must be non-negative")?;
        self.referenceLength = value; Ok(())
    }
    pub fn setKingdomTaxonId(&mut self, value: i32) -> HtsResult<()> {
        argument(value >= 0, "Taxon kingdom must be non-negative")?;
        self.kingdomTaxonId = value; Ok(())
    }
}
