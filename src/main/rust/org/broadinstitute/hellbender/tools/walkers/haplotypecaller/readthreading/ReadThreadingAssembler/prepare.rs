//! Inputs shared by the default read-threading path and the bypass path.
use super::ReadThreadingAssembler;
use crate::{
    assembly_based_caller_utils_native::{AssemblyReference, AssemblyRegionReads},
    assembly_result_set_native::{AssemblyResultSet, VariationEvents},
    failure::HtsResult,
    haplotype_event_map_native::EventMap,
    haplotype_event_native::Event,
    haplotype_native::Haplotype,
    queryname_sam::{exception, sam_error},
    read_clipper_native::ReadClipper,
    simple_interval::SimpleInterval,
};
use ruhtsjdk::htsjdk::samtools::{CigarOperator, SAMRecord};
use std::ops::Deref;

/// SAMRecord has inline caches and is large. Keep the common, unmodified
/// case to a single borrowed pointer plus the discriminant. Only clipped
/// records require storage owned by the threading input.
pub enum ThreadingRead<'a> {
    Original(&'a SAMRecord),
    HardClipped(Box<SAMRecord>),
}

impl Deref for ThreadingRead<'_> {
    type Target = SAMRecord;

    fn deref(&self) -> &Self::Target {
        match self {
            Self::Original(record) => record,
            Self::HardClipped(record) => record.as_ref(),
        }
    }
}

impl ThreadingRead<'_> {
    pub fn is_clipped(&self) -> bool {
        matches!(self, Self::HardClipped(_))
    }
}

/// Assembled graph order may place the reference after alternatives.
/// Keep the final reference index separate from its insertion order.
pub struct LocalAssembly<'a, 'span> {
    pub regionForGenotyping: &'a AssemblyRegionReads<'span>,
    pub fullReferenceWithPadding: Vec<u8>,
    pub paddedReferenceLoc: SimpleInterval,
    pub(super) haplotypes: Vec<Haplotype>,
    pub(super) referenceIndex: usize,
    variationEvents: Option<VariationEvents>,
}

impl LocalAssembly<'_, '_> {
    pub fn asAssemblyResultSet(&self) -> AssemblyResultSet<'_, ()> {
        AssemblyResultSet::fromSequenceGraph(
            &self.haplotypes,
            self.getReferenceHaplotype(),
            Some(&self.fullReferenceWithPadding),
            Some(&self.paddedReferenceLoc),
        )
    }

    /// The assembled haplotypes are immutable after findBestPaths. A changed
    /// MNP distance invalidates both the event maps and the sorted event set.
    pub fn getVariationEvents(&mut self, maxMnpDistance: i32) -> HtsResult<&[Event]> {
        if self
            .variationEvents
            .as_ref()
            .is_none_or(|e| e.maxMnpDistance() != maxMnpDistance)
        {
            let generated = self
                .asAssemblyResultSet()
                .getVariationEvents(maxMnpDistance)?;
            self.variationEvents = Some(generated);
        }
        Ok(self
            .variationEvents
            .as_ref()
            .expect("initialized above")
            .events())
    }

    pub fn eventMaps(&self) -> Option<&[EventMap]> {
        self.variationEvents
            .as_ref()
            .map(VariationEvents::eventMaps)
    }

    pub fn getReferenceHaplotype(&self) -> &Haplotype {
        &self.haplotypes[self.referenceIndex]
    }
    pub fn getHaplotypeList(&self) -> &[Haplotype] {
        &self.haplotypes
    }
    pub fn isVariationPresent(&self) -> bool {
        self.haplotypes.len() > 1
    }
    pub fn getHaplotypeCount(&self) -> usize {
        self.haplotypes.len()
    }
}

/// Genotyping retains the original reads. Only read threading sees
/// hard-clipped copies of records with remaining terminal soft clips.
pub struct LocalAssemblyInput<'a, 'span> {
    pub resultSet: LocalAssembly<'a, 'span>,
    pub correctedReads: Vec<ThreadingRead<'a>>,
}

impl ReadThreadingAssembler {
    /// The original method is named generateEmptyLLocalAssemblyResult.
    pub fn generateEmptyLLocalAssemblyResult<'a, 'span>(
        &self,
        assemblyRegion: &'a AssemblyRegionReads<'span>,
        mut reference: AssemblyReference,
    ) -> LocalAssembly<'a, 'span> {
        if reference.refHaplotype.getGenomeLocation() != Some(assemblyRegion.paddedSpan) {
            reference
                .refHaplotype
                .setGenomeLocation(assemblyRegion.paddedSpan.clone());
        }
        LocalAssembly {
            regionForGenotyping: assemblyRegion,
            fullReferenceWithPadding: reference.fullReferenceWithPadding,
            paddedReferenceLoc: reference.paddedReferenceLoc,
            haplotypes: vec![reference.refHaplotype],
            referenceIndex: 0,
            variationEvents: None,
        }
    }

    /// The portion of runLocalAssembly before graph construction. This
    /// overload accepts the original, finalized region without error correction.
    pub fn prepareLocalAssembly<'a, 'span>(
        &self,
        assemblyRegion: &'a AssemblyRegionReads<'span>,
        reference: AssemblyReference,
    ) -> HtsResult<LocalAssemblyInput<'a, 'span>> {
        if reference.fullReferenceWithPadding.len() != reference.paddedReferenceLoc.size() as usize
        {
            return Err(exception(
                "java.lang.IllegalArgumentException",
                "Reference bases and reference loc must be the same size.",
            ));
        }
        if self.pruneFactor < 0 {
            return Err(exception(
                "java.lang.IllegalArgumentException",
                "Pruning factor cannot be negative",
            ));
        }
        let mut correctedReads = Vec::with_capacity(assemblyRegion.reads.len());
        for original in &assemblyRegion.reads {
            let read = if original.getReadLength() != 0
                && original
                    .getCigar()
                    .map_err(sam_error)?
                    .getCigarElements()
                    .iter()
                    .any(|e| e.getOperator() == CigarOperator::S)
            {
                let mut copy = Box::new(original.clone());
                ReadClipper::hardClipSoftClippedBases(&mut copy)?;
                ThreadingRead::HardClipped(copy)
            } else {
                ThreadingRead::Original(original)
            };
            correctedReads.push(read);
        }
        let resultSet = self.generateEmptyLLocalAssemblyResult(assemblyRegion, reference);
        Ok(LocalAssemblyInput {
            resultSet,
            correctedReads,
        })
    }
}
