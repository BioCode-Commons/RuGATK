//! GATK 4.7 FlowBasedHaplotype. Both clipping directions operate on the
//! same monotone base offsets. No reversed copy of the sequence is needed.
#![allow(non_snake_case)]
use crate::{
    clipping_op_native::converted,
    failure::HtsResult,
    flow_based_key_codec::{baseArrayToKey, getKeyToBase},
    haplotype_region_walker::RegionHaplotype,
    read_utils_native::getReadIndexForReferenceCoordinate,
};
use ruhtsjdk::htsjdk::samtools::Cigar;

pub(crate) struct FlowBasedHaplotype {
    pub key: Vec<i32>,
    pub flowOrderArray: Vec<u8>,
    pub length: i32,
    flow2base: Vec<i32>,
    start: i32,
    cigar: Cigar,
}
impl FlowBasedHaplotype {
    pub fn new(hap: &RegionHaplotype, flowOrder: &str) -> HtsResult<Self> {
        let key = baseArrayToKey(&hap.bases, flowOrder)?;
        let flow2base = getKeyToBase(&key)?;
        let flowOrderArray = flowOrder.bytes().cycle().take(key.len()).collect();
        Ok(Self {
            key,
            flowOrderArray,
            length: hap.bases.len() as i32,
            flow2base,
            start: hap.genomeLocation.getStart(),
            cigar: converted(Ok(hap.cigar.clone()))?,
        })
    }

    pub fn readIndex(&self, pos: i32) -> i32 {
        getReadIndexForReferenceCoordinate(self.start, &self.cigar, pos).map_or(-1, |pair| pair.0)
    }

    pub fn findLeftClipping(&self, bases: i32) -> usize {
        if bases == 0 {
            return 0;
        }
        // flow2base is the offset immediately preceding each run.
        self.flow2base
            .partition_point(|&before| before < bases)
            .saturating_sub(1)
    }

    pub fn findRightClipping(&self, bases: i32) -> usize {
        if bases == 0 {
            return 0;
        }
        self.key.len()
            - self
                .flow2base
                .partition_point(|&before| before + 1 < self.length - bases)
    }
}
