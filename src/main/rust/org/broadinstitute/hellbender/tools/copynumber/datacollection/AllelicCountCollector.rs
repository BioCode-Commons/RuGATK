//! Single-sample AllelicCountCollector for the JVM-free LocusWalker.
#![allow(non_snake_case)]
use crate::{
    allelic_count::AllelicCount,
    allelic_count_collection::AllelicCountCollection,
    copy_number_argument_validation_utils::illegalArgument,
    failure::HtsResult,
    nucleotide::{Counter, Nucleotide},
    simple_interval::SimpleInterval,
    simple_sample_locatable_metadata::SimpleSampleLocatableMetadata,
};
use std::sync::Arc;

pub(crate) struct AllelicCountCollector {
    metadata: SimpleSampleLocatableMetadata,
    allelicCounts: Vec<AllelicCount>,
}

impl AllelicCountCollector {
    const BASES: [Nucleotide; 4] = [Nucleotide::A, Nucleotide::C, Nucleotide::G, Nucleotide::T];

    pub(crate) fn new(metadata: SimpleSampleLocatableMetadata) -> Self {
        Self {
            metadata,
            allelicCounts: Vec::new(),
        }
    }

    pub(crate) fn addBase(counter: &mut Counter, base: u8, quality: i8, minBaseQuality: i32) {
        if i32::from(quality) >= minBaseQuality {
            counter.addByte(base);
        }
    }

    pub(crate) fn collectAtLocus(
        &mut self,
        refBase: Nucleotide,
        nucleotideCounter: &Counter,
        contig: &str,
        position: i32,
    ) -> HtsResult<()> {
        if !Self::BASES.contains(&refBase) {
            return Ok(());
        }
        let mut totalBaseCount = 0i32;
        for base in Self::BASES {
            totalBaseCount = totalBaseCount.wrapping_add(nucleotideCounter.get(Some(base))? as i32);
        }
        let refReadCount = nucleotideCounter.get(Some(refBase))? as i32;
        // ALT_COUNT includes all non-reference A/C/G/T calls. ALT_NUCLEOTIDE
        // identifies just the most frequent of these bases.
        let altReadCount = totalBaseCount.wrapping_sub(refReadCount);
        let altBase = if altReadCount == 0 {
            Nucleotide::N
        } else {
            Self::inferAltFromPileupBaseCounts(nucleotideCounter, refBase)?
        };
        let interval =
            SimpleInterval::new(Some(contig), position, position).map_err(illegalArgument)?;
        self.allelicCounts.push(
            AllelicCount::new(
                Some(Arc::new(interval)),
                refReadCount,
                altReadCount,
                Some(refBase),
                Some(altBase),
            )
            .map_err(illegalArgument)?,
        );
        Ok(())
    }

    fn inferAltFromPileupBaseCounts(
        counts: &Counter,
        refBase: Nucleotide,
    ) -> HtsResult<Nucleotide> {
        let mut alt = Nucleotide::N;
        let mut highest = i64::MIN;
        for base in Self::BASES {
            if base == refBase {
                continue;
            }
            let count = counts.get(Some(base))?;
            if count > highest {
                highest = count;
                alt = base;
            }
        }
        Ok(alt)
    }

    pub(crate) fn getAllelicCounts(self) -> HtsResult<AllelicCountCollection> {
        AllelicCountCollection::new(self.metadata, self.allelicCounts)
    }

    pub(crate) fn collectFromCollector(&mut self, mut other: Self) {
        self.allelicCounts.append(&mut other.allelicCounts);
    }

    pub(crate) fn combine(mut first: Self, second: Self) -> Self {
        first.collectFromCollector(second);
        first
    }
}
