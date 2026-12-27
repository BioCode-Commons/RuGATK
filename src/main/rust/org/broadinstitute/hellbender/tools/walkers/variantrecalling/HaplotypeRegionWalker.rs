//! Sequential groups of HC_ haplotypes emitted by the original HaplotypeCaller.
#![allow(non_snake_case)]
use crate::{
    cigar_builder::CigarBuilder,
    cigar_utils::CigarElement,
    clipping_op_native::elements,
    failure::HtsResult,
    haplotype_based_variant_recaller_argument_collection::HaplotypeBasedVariantRecallerArgumentCollection,
    haplotype_event_map_native::HaplotypeAlignment,
    queryname_sam::{exception, sam_error},
    read_walker_native::open_reader,
    simple_interval::SimpleInterval,
};
use ruhtsjdk::htsjdk::samtools::{FactorySamReader, SAMRecord, SamReader};
use std::path::Path;

/// The BAM carries an aligned, non-reference Haplotype with zero offset in its span.
pub struct RegionHaplotype {
    pub genomeLocation: SimpleInterval,
    pub bases: Vec<u8>,
    pub cigar: Vec<CigarElement>,
}
impl RegionHaplotype {
    pub fn alignment(&self) -> HaplotypeAlignment<'_> {
        HaplotypeAlignment {
            bases: &self.bases,
            cigar: &self.cigar,
            alignmentStartHapwrtRef: 0,
            collapsed: false,
        }
    }
}

pub struct HaplotypeRegionWalker {
    samReader: FactorySamReader<'static>,
    walkerHaplotypes: Vec<RegionHaplotype>,
}
impl HaplotypeRegionWalker {
    pub fn new(
        vrArgs: &HaplotypeBasedVariantRecallerArgumentCollection,
        referencePath: &Path,
    ) -> HtsResult<Self> {
        let mut samReader = open_reader(
            &vrArgs.haplotypesBamFile,
            None,
            Some(referencePath),
            "STRICT",
            false,
        )?;
        // Validate all fetched BAM records. For HC_ selection the optional tags need not be materialized.
        samReader.prepare_packed_bam_queries();
        Ok(Self {
            samReader,
            walkerHaplotypes: Vec::new(),
        })
    }

    // The original keeps the first group in case of equal scores. Keep that
    // group's owned records and lend them to the callback at the end.
    pub fn forBest(
        &mut self,
        queryLoc: &SimpleInterval,
        action: impl FnOnce(&[RegionHaplotype]) -> HtsResult<()>,
    ) -> HtsResult<()> {
        let mut best = Vec::new();
        let mut score = 0.;
        self.groups(queryLoc, |group| {
            let s = Self::fitnessScore(queryLoc, group);
            if best.is_empty() || s > score {
                score = s;
                std::mem::swap(&mut best, group);
            }
            Ok(())
        })?;
        if !best.is_empty() {
            action(&best)?
        }
        Ok(())
    }
    pub fn fitnessScore(loc: &SimpleInterval, haplotypes: &[RegionHaplotype]) -> f64 {
        let Some(first) = haplotypes.first() else {
            return 0.;
        };
        let hloc = &first.genomeLocation;
        let before = 1.max(loc.getStart() - hloc.getStart());
        let after = 1.max(hloc.getEnd() - loc.getEnd());
        1.0 - 2.0 * (0.5 - before as f64 / before.wrapping_add(after) as f64).abs()
    }
    pub fn forEach(
        &mut self,
        queryLoc: &SimpleInterval,
        mut action: impl FnMut(&[RegionHaplotype]) -> HtsResult<()>,
    ) -> HtsResult<()> {
        self.groups(queryLoc, |group| action(group))
    }
    fn groups(
        &mut self,
        queryLoc: &SimpleInterval,
        mut action: impl FnMut(&mut Vec<RegionHaplotype>) -> HtsResult<()>,
    ) -> HtsResult<()> {
        let group = &mut self.walkerHaplotypes;
        group.clear();
        let mut iter = self
            .samReader
            .queryOverlappingSequence(queryLoc.getContig(), queryLoc.getStart(), queryLoc.getEnd())
            .map_err(crate::queryname_sam::reader_error)?;
        for row in iter.by_ref() {
            let record = row.map_err(crate::queryname_sam::reader_error)?;
            if !Self::isHaplotypeRecord(&record) {
                continue;
            }
            let loc = SimpleInterval::new(
                Some(record.getReferenceName()),
                record.getAlignmentStart(),
                record.getAlignmentEnd().map_err(sam_error)?,
            )
            .map_err(|e| exception("java.lang.IllegalArgumentException", e))?;
            if group.first().is_some_and(|h| h.genomeLocation != loc) {
                action(group)?;
                group.clear();
            }
            group.push(Self::buildHaplotype(&record, loc)?);
        }
        if !group.is_empty() {
            action(group)?
        }
        iter.close();
        Ok(())
    }
    fn isHaplotypeRecord(record: &SAMRecord) -> bool {
        record.getReadName().is_some_and(|s| s.starts_with("HC_"))
    }
    fn buildHaplotype(
        record: &SAMRecord,
        genomeLocation: SimpleInterval,
    ) -> HtsResult<RegionHaplotype> {
        let bases = record
            .tryGetReadBases()
            .map_err(sam_error)?
            .unwrap_or_default()
            .to_vec();
        let raw = record.getCigar().map_err(sam_error)?;
        let mut builder = CigarBuilder::new(false);
        for c in elements(raw) {
            builder.add(c)?
        }
        let cigar = builder.make()?;
        let n: i32 = cigar
            .iter()
            .filter(|c| c.consumes_read_bases)
            .map(|c| c.length)
            .sum();
        if n != bases.len() as i32 {
            return Err(exception(
                "java.lang.IllegalArgumentException",
                format!(
                    "Read length {} not equal to the read length of the cigar {n} {}",
                    bases.len(),
                    record.getCigarString().unwrap_or("*")
                ),
            ));
        }
        Ok(RegionHaplotype {
            genomeLocation,
            bases,
            cigar,
        })
    }
}
