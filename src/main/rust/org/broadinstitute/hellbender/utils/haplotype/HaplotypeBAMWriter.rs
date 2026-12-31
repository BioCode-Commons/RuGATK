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
use std::{borrow::Cow, collections::HashSet};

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

impl WriterType {
    pub(crate) fn from_cli(value: Option<&str>) -> HtsResult<Self> {
        Ok(match value.unwrap_or("CALLED_HAPLOTYPES") {
            "ALL_POSSIBLE_HAPLOTYPES" => Self::ALL_POSSIBLE_HAPLOTYPES,
            "CALLED_HAPLOTYPES" => Self::CALLED_HAPLOTYPES,
            "NO_HAPLOTYPES" => Self::NO_HAPLOTYPES,
            "CALLED_HAPLOTYPES_NO_READS" => Self::CALLED_HAPLOTYPES_NO_READS,
            v => return Err(crate::failure::Failure(1, format!(
                "Argument bam-writer-type has a bad value: {v}. '{v}' is not a valid value for WriterType. Allowed values are Possible values: {{ALL_POSSIBLE_HAPLOTYPES, CALLED_HAPLOTYPES, NO_HAPLOTYPES, CALLED_HAPLOTYPES_NO_READS}} "
            ))),
        })
    }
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
        match self.writerType {
            WriterType::CALLED_HAPLOTYPES | WriterType::CALLED_HAPLOTYPES_NO_READS => {
                if calledHaplotypes.is_empty() {
                    return Ok(());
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
                let best = bestHaplotypes.iter().copied().collect::<HashSet<_>>();
                self.writeHaplotypesAsReads(
                    haplotypes,
                    Some(&best),
                    paddedReferenceLoc,
                    callableRegion,
                )?;
            }
            WriterType::NO_HAPLOTYPES => {}
        }
        if self.writerType == WriterType::CALLED_HAPLOTYPES_NO_READS {
            return Ok(());
        }
        let Some((samples, reads)) = readLikelihoods else {
            return Ok(());
        };
        if samples.len() != reads.len() {
            return Err(internal("Read and likelihood sample counts differ"));
        }
        for (sample, group) in samples.iter().zip(reads) {
            for &id in sample.evidence() {
                let read = group
                    .get(id)
                    .ok_or_else(|| internal("Missing read for sample likelihood"))?;
                if read
                    .hasAttribute(ORIGINAL_SOFTCLIP_START_TAG)
                    .map_err(|e| sam_error(e.into()))?
                    || read
                        .hasAttribute(ORIGINAL_SOFTCLIP_END_TAG)
                        .map_err(|e| sam_error(e.into()))?
                {
                    let mut copy = read.clone();
                    copy.setAttribute(ORIGINAL_SOFTCLIP_START_TAG, None)
                        .map_err(|e| sam_error(e.into()))?;
                    copy.setAttribute(ORIGINAL_SOFTCLIP_END_TAG, None)
                        .map_err(|e| sam_error(e.into()))?;
                    self.writeReadAgainstHaplotype(Cow::Owned(copy))?;
                } else {
                    self.writeReadAgainstHaplotype(Cow::Borrowed(read))?;
                }
            }
        }
        Ok(())
    }

    fn writeReadAgainstHaplotype(&mut self, read: Cow<'_, SAMRecord>) -> HtsResult<()> {
        self.output.add(read)
    }

    fn writeHaplotypesAsReads(
        &mut self,
        haplotypes: &[&Haplotype],
        bestHaplotypes: Option<&HashSet<&Haplotype>>,
        paddedReferenceLoc: &SimpleInterval,
        callableRegion: Option<&SimpleInterval>,
    ) -> HtsResult<()> {
        for (i, &hap) in haplotypes.iter().enumerate() {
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
