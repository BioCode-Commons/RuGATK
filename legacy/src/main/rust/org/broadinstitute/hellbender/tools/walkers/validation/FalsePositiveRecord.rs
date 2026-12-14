//! The result row of GATK CountFalsePositives. Rates are reported per megabase.
#![allow(non_snake_case)]
pub struct FalsePositiveRecord {
    id: String,
    snp_false_positives: i64,
    indel_false_positives: i64,
    target_territory: i64,
}

impl FalsePositiveRecord {
    pub fn new(
        id: String,
        snp_false_positives: i64,
        indel_false_positives: i64,
        target_territory: i64,
    ) -> Self {
        Self {
            id,
            snp_false_positives,
            indel_false_positives,
            target_territory,
        }
    }

    pub fn getId(&self) -> &str {
        &self.id
    }

    pub fn getSnpFalsePositives(&self) -> i64 {
        self.snp_false_positives
    }

    pub fn getIndelFalsePositives(&self) -> i64 {
        self.indel_false_positives
    }

    pub fn getTargetTerritory(&self) -> i64 {
        self.target_territory
    }

    pub fn getSnpFalsePositiveRate(&self) -> f64 {
        (self.snp_false_positives as f64 / self.target_territory as f64) * 1e6
    }

    pub fn getIndelFalsePositiveRate(&self) -> f64 {
        (self.indel_false_positives as f64 / self.target_territory as f64) * 1e6
    }
}
