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
    read_error_corrector_native::{CorrectedRead, ReadErrorCorrector},
    simple_interval::SimpleInterval,
};
use ruhtsjdk::htsjdk::samtools::{CigarOperator, SAMRecord};
use std::ops::Deref;

/// SAMRecord has inline caches and is large. Keep the common, unmodified
/// case to a single borrowed pointer plus the discriminant. Corrected or
/// clipped records use storage owned only by the threading input.
pub enum ThreadingRead<'a> {
    Original(&'a SAMRecord),
    HardClipped(Box<SAMRecord>),
    Corrected(Box<SAMRecord>),
}

impl Deref for ThreadingRead<'_> {
    type Target = SAMRecord;

    fn deref(&self) -> &Self::Target {
        match self {
            Self::Original(record) => record,
            Self::HardClipped(record) | Self::Corrected(record) => record.as_ref(),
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
        self.prepareLocalAssemblyWithCorrector(assemblyRegion, reference, None)
    }

    pub fn prepareLocalAssemblyWithCorrector<'a, 'span>(
        &self,
        assemblyRegion: &'a AssemblyRegionReads<'span>,
        reference: AssemblyReference,
        corrector: Option<&mut dyn ReadErrorCorrector>,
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
        let corrected = if let Some(corrector) = corrector {
            corrector.correctReads(&assemblyRegion.reads)?
        } else {
            assemblyRegion.reads.iter().map(CorrectedRead::Original).collect()
        };
        let mut correctedReads = Vec::with_capacity(corrected.len());
        for read in corrected {
            let needsClip = read.getReadLength() != 0 && read.getCigar().map_err(sam_error)?
                .getCigarElements().iter().any(|e| e.getOperator() == CigarOperator::S);
            let threaded = if needsClip {
                let mut owned = match read {
                    CorrectedRead::Original(original) => Box::new(original.clone()),
                    CorrectedRead::Changed(owned) => owned,
                };
                ReadClipper::hardClipSoftClippedBases(&mut owned)?;
                ThreadingRead::HardClipped(owned)
            } else {
                match read {
                    CorrectedRead::Original(original) => ThreadingRead::Original(original),
                    CorrectedRead::Changed(owned) => ThreadingRead::Corrected(owned),
                }
            };
            correctedReads.push(threaded);
        }
        let resultSet = self.generateEmptyLLocalAssemblyResult(assemblyRegion, reference);
        Ok(LocalAssemblyInput {
            resultSet,
            correctedReads,
        })
    }
}

#[cfg(test)]
mod correction_ownership_tests {
    use super::*;
    use crate::{nearby_kmer_error_corrector_native::NearbyKmerErrorCorrector,
        read_threading_assembler_argument_collection::ReadThreadingAssemblerArgumentCollection};
    use ruhtsjdk::htsjdk::samtools::{SAMFileHeader, SAMSequenceRecord};
    use std::sync::Arc;

    fn read(header: &Arc<SAMFileHeader>, name: &str, bases: &[u8], cigar: &str) -> SAMRecord {
        let mut record = SAMRecord::new(header.clone());
        record.setReadName(Some(name)); record.setReadBases(bases.to_vec());
        record.setBaseQualities(vec![20; bases.len()]); record.setReferenceName("chrSynthetic").unwrap();
        record.setAlignmentStart(1); record.setCigarString(cigar); record
    }
    fn reference(span: &SimpleInterval) -> AssemblyReference {
        AssemblyReference { fullReferenceWithPadding: b"ACGTACGT".to_vec(),
            paddedReferenceLoc: span.clone(), refHaplotype: Haplotype::new(b"ACGTACGT",true).unwrap() }
    }
    #[test]
    fn hc_corrected_threading_keeps_genotyping_reads_unchanged() {
        let span=SimpleInterval::new(Some("chrSynthetic"),1,8).unwrap();
        let mut header=SAMFileHeader::new();header.addSequence(SAMSequenceRecord::new("chrSynthetic",1000).unwrap()).unwrap();let header=Arc::new(header);
        let reads=vec![read(&header,"solid1",b"ACG","3M"),read(&header,"solid2",b"ACG","3M"),read(&header,"solid3",b"ACG","3M"),read(&header,"error",b"ATG","3M")];
        let before:Vec<_>=reads.iter().map(|r|r.getSAMString().unwrap()).collect();
        let region=AssemblyRegionReads { paddedSpan:&span,reads,hardClippedPileupReads:vec![],finalized:true };
        let mut corrector=NearbyKmerErrorCorrector::new(3,6,3,false,b"ACGTACGT").unwrap();corrector.addReadsToKmers(&region.reads).unwrap();
        let assembler=ReadThreadingAssembler::new(&ReadThreadingAssemblerArgumentCollection::default(),2,false,false,|_|{}).unwrap();
        let prepared=assembler.prepareLocalAssemblyWithCorrector(&region,reference(&span),Some(&mut corrector)).unwrap();
        assert!(std::ptr::eq(prepared.resultSet.regionForGenotyping,&region));
        assert_eq!(prepared.correctedReads[3].getReadBases().unwrap(),b"ACG");
        assert_eq!(prepared.correctedReads[3].getBaseQualities().unwrap(),&[20,30,20]);
        assert!(matches!(prepared.correctedReads[3],ThreadingRead::Corrected(_)));
        assert!(!prepared.correctedReads[3].is_clipped());
        assert_eq!(region.reads.iter().map(|r|r.getSAMString().unwrap()).collect::<Vec<_>>(),before);
    }
    #[test]
    fn hc_read_correction_precedes_threading_soft_clip_removal() {
        let span=SimpleInterval::new(Some("chrSynthetic"),1,8).unwrap();
        let mut header=SAMFileHeader::new();header.addSequence(SAMSequenceRecord::new("chrSynthetic",1000).unwrap()).unwrap();let header=Arc::new(header);
        let original=read(&header,"soft",b"TACGT","1S3M1S");let before=original.getSAMString().unwrap();
        let region=AssemblyRegionReads {paddedSpan:&span,reads:vec![original],hardClippedPileupReads:vec![],finalized:true};
        let mut corrector=NearbyKmerErrorCorrector::new(3,6,20,false,b"ACGTACGT").unwrap();
        let assembler=ReadThreadingAssembler::new(&ReadThreadingAssemblerArgumentCollection::default(),2,false,false,|_|{}).unwrap();
        let prepared=assembler.prepareLocalAssemblyWithCorrector(&region,reference(&span),Some(&mut corrector)).unwrap();
        assert_eq!(corrector.readErrorCorrectionStats.numBasesCorrected,5);
        assert_eq!(prepared.correctedReads[0].getReadBases().unwrap(),b"ACG");
        assert!(prepared.correctedReads[0].is_clipped());
        assert_eq!(region.reads[0].getSAMString().unwrap(),before);
    }
    #[test]
    fn junction_tree_and_sequence_assembly_recover_the_same_substitution() -> HtsResult<()> {
        use crate::assembly_based_caller_argument_collection::AssemblyBasedCallerArgumentCollection;
        use crate::{base_vertex::GraphContext, cigar_utils::CigarElement};
        let bases = b"AAACAAGGTTGGGTTCGAGCGGGGTTCTCTCGAAGTTCTTGGTAATATAGGGGGCCCC";
        let mut alt=bases.to_vec();
        alt[27]=b'A';
        let len=bases.len() as i32;
        let span=SimpleInterval::new(Some("chrSynthetic"),1,len).unwrap();
        let mut header=SAMFileHeader::new();
        header.addSequence(SAMSequenceRecord::new("chrSynthetic",1000).unwrap()).unwrap();
        let header=Arc::new(header);
        let cigar=format!("{len}M");
        let reads=(0..12).map(|i|read(&header,&format!("pair{i}"),if i%2==0{&bases[..]}else{&alt},&cigar)).collect();
        let region=AssemblyRegionReads{paddedSpan:&span,reads,hardClippedPileupReads:vec![],finalized:true};
        for linked in [false,true]{
            let mut args=AssemblyBasedCallerArgumentCollection::default();
            args.assemblerArgs.useLinkedDeBruijnGraph=linked;
            args.assemblerArgs.haplotypeHistogramOutput=Some("counts.txt".into());
            args.assemblerArgs.assemblerArgs.kmerSizes=vec![11];
            let engine=args.createReadThreadingAssembler()?;
            assert_eq!(engine.generateSeqGraph,!linked);
            let mut ref_hap=Haplotype::new(bases,true)?;
            ref_hap.setCigar(&[CigarElement{length:len,operator:b'M',consumes_read_bases:true,consumes_reference_bases:true}])?;
            let reference=AssemblyReference{fullReferenceWithPadding:bases.to_vec(),paddedReferenceLoc:span.clone(),refHaplotype:ref_hap};
            let result=engine.runLocalAssembly(&mut GraphContext::default(),&region,reference,&header,args.danglingEndSWParameters,args.haplotypeToReferenceSWParameters)?;
            assert_eq!(result.getReferenceHaplotype().getBases(),&bases[..]);
            assert_eq!(result.getHaplotypeCount(),2,"linked={linked}");
            let stats=engine.debugOutput.as_ref().unwrap();
            assert_eq!(stats.haplotypeHistogram.borrow().toString()?,"2,1");
            assert_eq!(stats.kmersUsedHistogram.borrow().toString()?,"11,1");
            let recovered=result.getHaplotypeList().iter().find(|h|!h.isReference()).unwrap();
            assert_eq!(recovered.getBases(),alt.as_slice());
            assert_eq!(recovered.getKmerSize(),11);
            assert!(recovered.getScore().is_finite());
            assert_eq!(recovered.getGenomeLocation(),Some(&span));
            assert!(recovered.getCigar().is_some());
        }
        Ok(())
    }
}
