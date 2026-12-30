//! Default assembly and reference-only bypass. Caller-provided reads belong
//! to the padded interval and keep ownership of both finalized read tracks.
use super::{
    finalize::finalizeRegionForSamples, prepareAssemblyReference, AssemblyRegionReads,
    FinalizationOptions,
};
use crate::{
    assembly_based_caller_argument_collection::AssemblyBasedCallerArgumentCollection,
    base_vertex::GraphContext,
    failure::HtsResult,
    read_threading_assembler_native::{LocalAssembly, ReadThreadingAssembler},
    reference_context_native::ReferenceContext,
    sample_list::SampleList,
};
use ruhtsjdk::htsjdk::samtools::SAMFileHeader;

#[allow(clippy::too_many_arguments)]
pub fn assembleReads<'a, 'span>(
    region: &'a mut AssemblyRegionReads<'span>,
    argumentCollection: &AssemblyBasedCallerArgumentCollection,
    header: &SAMFileHeader,
    sampleList: &impl SampleList,
    referenceReader: &mut ReferenceContext,
    assemblyEngine: &ReadThreadingAssembler,
    context: &mut GraphContext,
    correctOverlappingBaseQualities: bool,
    bypassAssembly: bool,
) -> HtsResult<LocalAssembly<'a, 'span>> {
    let opts = &argumentCollection.assemblerArgs.assemblerArgs;
    let args = FinalizationOptions {
        errorCorrectReads: opts.errorCorrectReads,
        dontUseSoftClippedBases: argumentCollection.dontUseSoftClippedBases,
        minTailQuality: argumentCollection.minBaseQualityScore.wrapping_sub(1),
        correctOverlappingBaseQualities,
        softClipLowQualityEnds: argumentCollection.softClipLowQualityEnds,
        overrideSoftclipFragmentCheck: argumentCollection.overrideSoftclipFragmentCheck,
        trackHardclippedReads: true,
    };
    finalizeRegionForSamples(region, header, sampleList, &args)?;
    let reference = prepareAssemblyReference(region.paddedSpan, referenceReader)?;
    let mut pileup = (opts.pileupErrorCorrectionLogOdds != f64::NEG_INFINITY)
        .then(|| crate::pileup_read_error_corrector_native::PileupReadErrorCorrector::new(
            opts.pileupErrorCorrectionLogOdds, header));
    // The original production path constructs this corrector but does not
    // prepopulate its k-mer counter. Keep that behavior; direct users can call
    // addReadsToKmers before supplying a corrector to the assembler.
    let mut nearby = if pileup.is_none() && opts.errorCorrectReads {
        Some(crate::nearby_kmer_error_corrector_native::NearbyKmerErrorCorrector::new(
            opts.kmerLengthForReadErrorCorrection, 6, opts.minObservationsForKmerToBeSolid,
            assemblyEngine.debug, &reference.fullReferenceWithPadding,
        )?)
    } else { None };
    if bypassAssembly {
        return Ok(assemblyEngine.generateEmptyLLocalAssemblyResult(region, reference));
    }
    let result = assemblyEngine.runLocalAssemblyWithCorrector(
        context,
        region,
        reference,
        if let Some(corrector) = pileup.as_mut() {
            Some(corrector as &mut dyn crate::read_error_corrector_native::ReadErrorCorrector)
        } else {
            nearby.as_mut().map(|corrector| corrector as &mut dyn crate::read_error_corrector_native::ReadErrorCorrector)
        },
        header,
        argumentCollection.getDanglingEndSWParameters(),
        argumentCollection.getHaplotypeToReferenceSWParameters(),
    );
    if crate::command_line_program_native::infoEnabled() {
        if let Some(corrector) = nearby {
            for message in corrector.debugMessages { eprintln!("{message}"); }
        }
    }
    result
}
