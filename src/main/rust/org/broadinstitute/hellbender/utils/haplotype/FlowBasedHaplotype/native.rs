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
    alignment: Option<(i32, Cigar)>,
}
impl FlowBasedHaplotype {
    pub fn new(hap: &RegionHaplotype, flowOrder: &str) -> HtsResult<Self> {
        let mut result = Self::fromBases(&hap.bases, flowOrder)?;
        result.alignment = Some((
            hap.genomeLocation.getStart(),
            converted(Ok(hap.cigar.clone()))?,
        ));
        Ok(result)
    }

    /// FASTA haplotypes have neither a genomic interval nor an alignment.
    pub fn fromBases(bases: &[u8], flowOrder: &str) -> HtsResult<Self> {
        let key = baseArrayToKey(bases, flowOrder)?;
        let flow2base = getKeyToBase(&key)?;
        let flowOrderArray = flowOrder.bytes().cycle().take(key.len()).collect();
        Ok(Self {
            key,
            flowOrderArray,
            length: bases.len() as i32,
            flow2base,
            alignment: None,
        })
    }

    pub fn readIndex(&self, pos: i32) -> i32 {
        self.alignment
            .as_ref()
            .and_then(|(start, cigar)| getReadIndexForReferenceCoordinate(*start, cigar, pos))
            .map_or(-1, |pair| pair.0)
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
