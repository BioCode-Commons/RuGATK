//! HaplotypeCaller BAM-out record construction, before destination sorting.
#![allow(non_snake_case, non_camel_case_types)]
use crate::{
    allele_likelihoods_native::SampleEvidenceLikelihoods,
    assembly_based_caller_utils_native::CALLABLE_REGION_TAG,
    failure::HtsResult,
    haplotype_bam_destination_native::HaplotypeReadSink,
    haplotype_native::Haplotype,
    queryname_sam::{exception, sam_error},
    reference_confidence_model::{ORIGINAL_SOFTCLIP_END_TAG, ORIGINAL_SOFTCLIP_START_TAG},
    simple_interval::SimpleInterval,
    variant_walker_base_native::internal,
};
use ruhtsjdk::htsjdk::samtools::{
    Cigar, CigarElement, CigarOperator, SAMFlag, SAMRecord, SAMTag, SAMTagValue,
};
use std::{borrow::{Borrow, Cow}, collections::HashSet};

pub const DEFAULT_HAPLOTYPE_READ_GROUP_ID: &str = "ArtificialHaplotypeRG";
pub const DEFAULT_GATK3_HAPLOTYPE_READ_GROUP_ID: &str = "ArtificialHaplotype";
const BEST_HAPLOTYPE_MQ: i32 = 60;
const OTHER_MQ: i32 = 0;

#[derive(Clone, Copy, Debug, Eq, PartialEq)]
pub enum WriterType {
    ALL_POSSIBLE_HAPLOTYPES,
    CALLED_HAPLOTYPES,
    NO_HAPLOTYPES,
    CALLED_HAPLOTYPES_NO_READS,
}

pub struct HaplotypeBAMWriter<D> {
    uniqueNameCounter: i64,
    addSpecialTag: bool,
    output: D,
    writerType: WriterType,
}
impl<D: HaplotypeReadSink> HaplotypeBAMWriter<D> {
    pub fn withDestination(writerType: WriterType, output: D) -> Self {
        Self {
            uniqueNameCounter: 1,
            addSpecialTag: false,
            output,
            writerType,
        }
    }
    pub fn close(&mut self) -> HtsResult<()> {
        self.output.close()
    }
    pub fn setAddSpecialTag(&mut self, addSpecialTag: bool) {
        self.addSpecialTag = addSpecialTag;
    }

    /// The caller supplies calledHaplotypes in the iteration order of its
    /// support set. No sorting or copying of haplotype objects occurs here.
    pub fn writeReadsAlignedToHaplotypes(
        &mut self,
        haplotypes: &[&Haplotype],
        paddedReferenceLoc: &SimpleInterval,
        bestHaplotypes: &[&Haplotype],
        calledHaplotypes: &[&Haplotype],
        readLikelihoods: Option<(&[SampleEvidenceLikelihoods], &[&[SAMRecord]])>,
        callableRegion: Option<&SimpleInterval>,
    ) -> HtsResult<()> {
        self.writeGroups::<_, _, SAMRecord>(
            haplotypes, paddedReferenceLoc, Some(bestHaplotypes), calledHaplotypes,
            readLikelihoods, callableRegion,
        )
    }

    /// Local HC passes its original contiguous assembly in both haplotype
    /// arguments. Do not create a second view or a membership set for it.
    pub(crate) fn writeReadsAlignedToHaplotypesCow(
        &mut self,
        haplotypes: &[Haplotype],
        paddedReferenceLoc: &SimpleInterval,
        calledHaplotypes: &[&Haplotype],
        readLikelihoods: (&[SampleEvidenceLikelihoods], &[Vec<Cow<'_, SAMRecord>>]),
        callableRegion: &SimpleInterval,
    ) -> HtsResult<()> {
        self.writeGroups::<_, _, Cow<'_, SAMRecord>>(
            haplotypes, paddedReferenceLoc, None, calledHaplotypes,
            Some(readLikelihoods), Some(callableRegion),
        )
    }

    fn writeGroups<H, G, R>(
        &mut self,
        haplotypes: &[H],
        paddedReferenceLoc: &SimpleInterval,
        bestHaplotypes: Option<&[&Haplotype]>,
        calledHaplotypes: &[&Haplotype],
        readLikelihoods: Option<(&[SampleEvidenceLikelihoods], &[G])>,
        callableRegion: Option<&SimpleInterval>,
    ) -> HtsResult<()>
    where
        H: Borrow<Haplotype>,
        G: AsRef<[R]>,
        R: Borrow<SAMRecord>,
    {
        if !self.writeHaplotypeRecords(
            haplotypes, paddedReferenceLoc, bestHaplotypes, calledHaplotypes, callableRegion,
        )? {
            return Ok(());
        }
        let Some((samples, reads)) = readLikelihoods else {
            return Ok(());
        };
        if samples.len() != reads.len() {
            return Err(internal("Read and likelihood sample counts differ"));
        }
        for (sample, group) in samples.iter().zip(reads) {
            self.writeSample::<R>(sample.evidence(), group.as_ref())?;
        }
        Ok(())
    }

    /// The local VCF caller has finished with the record groups. Pass an
    /// owned realignment directly to the destination, which also owns its
    /// asynchronous queue entries. No record is taken before haplotype output.
    pub(crate) fn writeAndReleaseReadsAlignedToHaplotypes(
        &mut self,
        haplotypes: &[Haplotype],
        paddedReferenceLoc: &SimpleInterval,
        calledHaplotypes: &[&Haplotype],
        readLikelihoods: (&[SampleEvidenceLikelihoods], &mut [Vec<Cow<'_, SAMRecord>>]),
        callableRegion: &SimpleInterval,
    ) -> HtsResult<()> {
        if !self.writeHaplotypeRecords(
            haplotypes, paddedReferenceLoc, None, calledHaplotypes, Some(callableRegion),
        )? {
            return Ok(());
        }
        let (samples, reads) = readLikelihoods;
        if samples.len() != reads.len() {
            return Err(internal("Read and likelihood sample counts differ"));
        }
        for (sample, group) in samples.iter().zip(reads) {
            let ids = sample.evidence();
            if ids.windows(2).any(|pair| pair[0] >= pair[1]) {
                // A later column may still refer to an earlier record.
                self.writeSample(ids, group.as_slice())?;
                continue;
            }
            let mut records = std::mem::take(group).into_iter();
            let mut next = 0;
            for &id in ids {
                // Skip filtered columns. The remaining annotation-only
                // suffix is discarded with the iterator.
                let read = records.nth(id - next)
                    .ok_or_else(|| internal("Missing read for sample likelihood"))?;
                self.writeEvidenceRead(read)?;
                next = id + 1;
            }
        }
        Ok(())
    }

    /// Java emits the haplotypes first, and may suppress all evidence for
    /// an empty called set or for CALLED_HAPLOTYPES_NO_READS.
    fn writeHaplotypeRecords<H: Borrow<Haplotype>>(
        &mut self,
        haplotypes: &[H],
        paddedReferenceLoc: &SimpleInterval,
        bestHaplotypes: Option<&[&Haplotype]>,
        calledHaplotypes: &[&Haplotype],
        callableRegion: Option<&SimpleInterval>,
    ) -> HtsResult<bool> {
        match self.writerType {
            WriterType::CALLED_HAPLOTYPES | WriterType::CALLED_HAPLOTYPES_NO_READS => {
                if calledHaplotypes.is_empty() {
                    return Ok(false);
                }
                self.writeHaplotypesAsReads(
                    calledHaplotypes,
                    None,
                    paddedReferenceLoc,
                    callableRegion,
                )?;
            }
            WriterType::ALL_POSSIBLE_HAPLOTYPES => {
                // Only contains() is observed. The records use the input order.
                let best = bestHaplotypes.map(|items| items.iter().copied().collect::<HashSet<_>>());
                self.writeHaplotypesAsReads(
                    haplotypes,
                    best.as_ref(),
                    paddedReferenceLoc,
                    callableRegion,
                )?;
            }
            WriterType::NO_HAPLOTYPES => {}
        }
        Ok(self.writerType != WriterType::CALLED_HAPLOTYPES_NO_READS)
    }

    fn writeSample<R: Borrow<SAMRecord>>(
        &mut self,
        ids: &[usize],
        reads: &[R],
    ) -> HtsResult<()> {
        for &id in ids {
            let read: &SAMRecord = reads.get(id)
                .ok_or_else(|| internal("Missing read for sample likelihood"))?
                .borrow();
            self.writeEvidenceRead(Cow::Borrowed(read))?;
        }
        Ok(())
    }

    fn writeEvidenceRead(&mut self, mut read: Cow<'_, SAMRecord>) -> HtsResult<()> {
        if read.hasAttribute(ORIGINAL_SOFTCLIP_START_TAG)
            .map_err(|e| sam_error(e.into()))?
            || read.hasAttribute(ORIGINAL_SOFTCLIP_END_TAG)
                .map_err(|e| sam_error(e.into()))?
        {
            let output = read.to_mut();
            output.setAttribute(ORIGINAL_SOFTCLIP_START_TAG, None)
                .map_err(|e| sam_error(e.into()))?;
            output.setAttribute(ORIGINAL_SOFTCLIP_END_TAG, None)
                .map_err(|e| sam_error(e.into()))?;
        }
        self.writeReadAgainstHaplotype(read)
    }

    fn writeReadAgainstHaplotype(&mut self, read: Cow<'_, SAMRecord>) -> HtsResult<()> {
        self.output.add(read)
    }

    fn writeHaplotypesAsReads<H: Borrow<Haplotype>>(
        &mut self,
        haplotypes: &[H],
        bestHaplotypes: Option<&HashSet<&Haplotype>>,
        paddedReferenceLoc: &SimpleInterval,
        callableRegion: Option<&SimpleInterval>,
    ) -> HtsResult<()> {
        for (i, item) in haplotypes.iter().enumerate() {
            let hap: &Haplotype = item.borrow();
            let best = bestHaplotypes.is_none_or(|set| set.contains(hap));
            self.writeHaplotype(
                hap,
                paddedReferenceLoc,
                best,
                callableRegion,
                None,
                i as i32,
            )?;
        }
        Ok(())
    }

    /// At assembly checkpoints the Java Locatable is the original AssemblyRegion.
    /// CR uses its complete toString(), whereas XS contains only its coordinates.
    pub(crate) fn writeAssemblyRegion(
        &mut self,
        haplotypes: &[&Haplotype],
        paddedReferenceLoc: &SimpleInterval,
        callableRegion: &SimpleInterval,
        isActive: bool,
        readCount: usize,
    ) -> HtsResult<()> {
        let label = format!(
            "AssemblyRegion {} active?={} nReads={}",
            callableRegion.toString(),
            isActive,
            readCount
        );
        // The checkpoint passes an empty set of best haplotypes and no reads.
        for (i, &hap) in haplotypes.iter().enumerate() {
            self.writeHaplotype(
                hap,
                paddedReferenceLoc,
                false,
                Some(callableRegion),
                Some(&label),
                i as i32,
            )?;
        }
        Ok(())
    }

    fn writeHaplotype(
        &mut self,
        haplotype: &Haplotype,
        paddedRefLoc: &SimpleInterval,
        isAmongBestHaplotypes: bool,
        callableRegion: Option<&SimpleInterval>,
        label: Option<&str>,
        haplotype_count: i32,
    ) -> HtsResult<()> {
        let destination = self.output.destination();
        let header = destination.getBAMOutputHeader();
        let mut record = SAMRecord::new(header.clone());
        record.setReadBases(haplotype.getBases().to_vec());
        record.setAlignmentStart(
            paddedRefLoc
                .getStart()
                .wrapping_add(haplotype.getAlignmentStartHapwrtRef()),
        );
        // The upstream literal '!' is a raw byte here (Phred 33).
        record.setBaseQualities(vec![b'!'; haplotype.getBases().len()]);
        if let Some(elements) = haplotype.getCigar() {
            let mut cigar = Cigar::new();
            for element in elements {
                let op = CigarOperator::characterToEnum(i32::from(element.operator))?;
                cigar.add(CigarElement::new(element.length, op)?);
            }
            record.setCigar(cigar);
        } else {
            record.setCigar(None);
        }
        record.setMappingQuality(if isAmongBestHaplotypes {
            BEST_HAPLOTYPE_MQ
        } else {
            OTHER_MQ
        });
        let tag = destination.getHaplotypeSampleTag();
        let name = format!("{}_{}_{}", tag, self.uniqueNameCounter, haplotype_count);
        self.uniqueNameCounter = self.uniqueNameCounter.wrapping_add(1);
        record.setReadName(name.as_str());
        record
            .setAttribute(tag, SAMTagValue::Integer(haplotype.hashCode()))
            .map_err(|e| sam_error(e.into()))?;
        record.setReadUnmappedFlag(false);
        record
            .setReferenceIndex(header.getSequenceIndex(paddedRefLoc.getContig()))
            .map_err(sam_error)?;
        let id = destination
            .getHaplotypeReadGroupID()
            .ok_or_else(|| exception("java.util.NoSuchElementException", "No value present"))?;
        record
            .setAttribute(SAMTag::RG, SAMTagValue::String(id.to_owned()))
            .map_err(|e| sam_error(e.into()))?;
        record.setFlags(SAMFlag::READ_REVERSE_STRAND.intValue());
        if let Some(region) = callableRegion {
            record
                .setAttribute(
                    CALLABLE_REGION_TAG,
                    SAMTagValue::String(label.map_or_else(|| region.toString(), str::to_owned)),
                )
                .map_err(|e| sam_error(e.into()))?;
        }
        if haplotype.isCollapsed() {
            record
                .setAttribute("XC", SAMTagValue::String("1".into()))
                .map_err(|e| sam_error(e.into()))?;
        }
        if self.addSpecialTag {
            let region = callableRegion
                .map(|r| format!("{}:{}-{}", r.getContig(), r.getStart(), r.getEnd()))
                .unwrap_or_default();
            let value = format!(
                "{},{},{},{}",
                i32::from(haplotype.isReference()),
                rupicard_jdk::java::lang::double::toString(haplotype.getScore()),
                haplotype.getAlignmentStartHapwrtRef(),
                region
            );
            record
                .setAttribute("XS", SAMTagValue::String(value))
                .map_err(|e| sam_error(e.into()))?;
        }
        self.output.add(Cow::Owned(record))
    }
}
