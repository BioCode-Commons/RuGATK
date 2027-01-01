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
        // The accumulator only reads the record. When the original OQ tag is
        // provably absent, leave the remaining BAM attributes undecoded.
        const OQ: i16 = i16::from_le_bytes(*b"OQ");
        let original = if self.useOriginalQualities && !read.pending_bam_tags_absent(&[OQ]) {
            read.getOriginalBaseQualities()
                .map_err(|e| Failure(3, e.to_string()))?
        } else {
            None
        };
        // Borrow validated quality bytes directly on the final read-only
        // pass. Null, modified or incomplete fields use the checked getter.
        let quals = match original.as_deref().or_else(|| read.pending_bam_qualities()) {
            Some(values) => values,
            None => read
                .tryGetBaseQualities()
                .map_err(|e| Failure(3, e.to_string()))?
                .unwrap_or_default(),
        };
        self.addQualities(quals, isPfRead);
        Ok(())
    }

    // The RuHTSJDK metric view only projects complete records without OQ.
    // The checked quality count is therefore also the sequence length.
    pub(crate) fn addPackedRead(&mut self, flags: u16, quals: &[u8]) {
        let length = quals.len() as i64;
        let isPfRead = flags & 0x200 == 0;
        self.TOTAL_READS = self.TOTAL_READS.wrapping_add(1);
        self.TOTAL_BASES = self.TOTAL_BASES.wrapping_add(length);
        if isPfRead {
            self.PF_READS = self.PF_READS.wrapping_add(1);
            self.PF_BASES = self.PF_BASES.wrapping_add(length);
        }
        self.addQualities(quals, isPfRead);
    }

    fn addQualities(&mut self, quals: &[u8], isPfRead: bool) {
        let (mut total, mut q20, mut q30) = (0i64, 0i64, 0i64);
        // Each SSE2 lane counts at most 255 matches before widening. Flip
        // the sign bit to sum signed Java quality bytes with unsigned SAD.
        // Subtract the resulting bias of 16 * 128 per complete group.
        #[cfg(all(target_arch = "x86_64", target_feature = "sse2"))]
        // SAFETY: cfg guarantees SSE2. Each load is unaligned and stays
        // inside a complete array obtained from this slice.
        let quals = unsafe {
            use std::arch::x86_64::*;
            let (groups, tail) = quals.as_chunks::<16>();
            let zero = _mm_setzero_si128();
            let mut biased = zero;
            let mut cnt20 = zero;
            let mut cnt30 = zero;
            for batch in groups.chunks(255) {
                let mut a = zero;
                let mut b = zero;
                for group in batch {
                    let v = _mm_loadu_si128(group.as_ptr().cast());
                    let offset = _mm_xor_si128(v, _mm_set1_epi8(-128));
                    biased = _mm_add_epi64(biased, _mm_sad_epu8(offset, zero));
                    // A matching signed comparison returns -1 in its lane.
                    a = _mm_sub_epi8(a, _mm_cmpgt_epi8(v, _mm_set1_epi8(19)));
                    b = _mm_sub_epi8(b, _mm_cmpgt_epi8(v, _mm_set1_epi8(29)));
                }
                cnt20 = _mm_add_epi64(cnt20, _mm_sad_epu8(a, zero));
                cnt30 = _mm_add_epi64(cnt30, _mm_sad_epu8(b, zero));
            }
            let both = |v| _mm_cvtsi128_si64(_mm_add_epi64(v, _mm_srli_si128(v, 8)));
            total += both(biased).wrapping_sub((groups.len() as i64).wrapping_mul(2048));
            q20 += both(cnt20);
            q30 += both(cnt30);
            tail
        };
        // For 2^24 signed bytes the sum is in [-2^31, 127 * 2^24].
        // Widen each block before combining exceptionally long reads.
        for block in quals.chunks(1 << 24) {
            let (mut sum, mut n20, mut n30) = (0i32, 0i32, 0i32);
            for &q in block {
                let qual = q as i8;
                sum += i32::from(qual);
                n20 += i32::from(qual >= 20);
                n30 += i32::from(qual >= 30);
            }
            total += i64::from(sum);
            q20 += i64::from(n20);
            q30 += i64::from(n30);
        }
        self.Q20_EQUIVALENT_YIELD = self.Q20_EQUIVALENT_YIELD.wrapping_add(total);
        self.Q20_BASES = self.Q20_BASES.wrapping_add(q20);
        self.Q30_BASES = self.Q30_BASES.wrapping_add(q30);
        if isPfRead {
            self.PF_Q20_EQUIVALENT_YIELD = self.PF_Q20_EQUIVALENT_YIELD.wrapping_add(total);
            self.PF_Q20_BASES = self.PF_Q20_BASES.wrapping_add(q20);
            self.PF_Q30_BASES = self.PF_Q30_BASES.wrapping_add(q30);
        }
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
