//! The original accumulator uses Java ints for read counters and longs
//! for base counters. Signed quality bytes are added before any division.
#![allow(non_snake_case)]
use crate::{
    failure::{Failure, HtsResult},
    read_walker_native::getLength,
};
use ruhtsjdk::htsjdk::samtools::{
    metrics::{MetricBase, MetricField},
    SAMRecord,
};

#[derive(Default)]
pub(crate) struct QualityYieldMetrics {
    useOriginalQualities: bool,
    TOTAL_READS: i32,
    PF_READS: i32,
    READ_LENGTH: i32,
    TOTAL_BASES: i64,
    PF_BASES: i64,
    Q20_BASES: i64,
    PF_Q20_BASES: i64,
    Q30_BASES: i64,
    PF_Q30_BASES: i64,
    Q20_EQUIVALENT_YIELD: i64,
    PF_Q20_EQUIVALENT_YIELD: i64,
}

impl QualityYieldMetrics {
    pub(crate) fn setUseOriginalQualities(mut self, useOriginalQualities: bool) -> Self {
        self.useOriginalQualities = useOriginalQualities;
        self
    }

    pub(crate) fn addRead(&mut self, read: &SAMRecord) -> HtsResult<()> {
        self.TOTAL_READS = self.TOTAL_READS.wrapping_add(1);
        let length = i64::from(getLength(read)?);
        let isPfRead = !read.getReadFailsVendorQualityCheckFlag();
        if isPfRead {
            self.PF_READS = self.PF_READS.wrapping_add(1);
            self.PF_BASES = self.PF_BASES.wrapping_add(length);
        }
        self.TOTAL_BASES = self.TOTAL_BASES.wrapping_add(length);
        let original = if self.useOriginalQualities {
            read.getOriginalBaseQualities()
                .map_err(|e| Failure(3, e.to_string()))?
        } else {
            None
        };
        let quals = match original.as_deref() {
            Some(values) => values,
            None => read
                .tryGetBaseQualities()
                .map_err(|e| Failure(3, e.to_string()))?
                .unwrap_or_default(),
        };
        // Fold into per-read totals so the quality slice is visited only once.
        // Even the longest Java byte array's totals fit in a signed long.
        let (mut total, mut q20, mut q30) = (0i64, 0i64, 0i64);
        for &q in quals {
            let qual = q as i8;
            total += i64::from(qual);
            q20 += i64::from(qual >= 20);
            q30 += i64::from(qual >= 30);
        }
        self.Q20_EQUIVALENT_YIELD = self.Q20_EQUIVALENT_YIELD.wrapping_add(total);
        self.Q20_BASES = self.Q20_BASES.wrapping_add(q20);
        self.Q30_BASES = self.Q30_BASES.wrapping_add(q30);
        if isPfRead {
            self.PF_Q20_EQUIVALENT_YIELD = self.PF_Q20_EQUIVALENT_YIELD.wrapping_add(total);
            self.PF_Q20_BASES = self.PF_Q20_BASES.wrapping_add(q20);
            self.PF_Q30_BASES = self.PF_Q30_BASES.wrapping_add(q30);
        }
        Ok(())
    }

    // Consuming the accumulator prevents additional reductions after finish.
    pub(crate) fn finish(mut self) -> MetricBase {
        self.READ_LENGTH = if self.TOTAL_READS == 0 {
            0
        } else {
            self.TOTAL_BASES.wrapping_div(i64::from(self.TOTAL_READS)) as i32
        };
        self.Q20_EQUIVALENT_YIELD /= 20;
        self.PF_Q20_EQUIVALENT_YIELD /= 20;
        MetricBase::withFields(
            "org.broadinstitute.hellbender.metrics.QualityYieldMetrics",
            [
                MetricField::new("TOTAL_READS", self.TOTAL_READS),
                MetricField::new("PF_READS", self.PF_READS),
                MetricField::new("READ_LENGTH", self.READ_LENGTH),
                MetricField::new("TOTAL_BASES", self.TOTAL_BASES),
                MetricField::new("PF_BASES", self.PF_BASES),
                MetricField::new("Q20_BASES", self.Q20_BASES),
                MetricField::new("PF_Q20_BASES", self.PF_Q20_BASES),
                MetricField::new("Q30_BASES", self.Q30_BASES),
                MetricField::new("PF_Q30_BASES", self.PF_Q30_BASES),
                MetricField::new("Q20_EQUIVALENT_YIELD", self.Q20_EQUIVALENT_YIELD),
                MetricField::new("PF_Q20_EQUIVALENT_YIELD", self.PF_Q20_EQUIVALENT_YIELD),
            ],
        )
    }
}
