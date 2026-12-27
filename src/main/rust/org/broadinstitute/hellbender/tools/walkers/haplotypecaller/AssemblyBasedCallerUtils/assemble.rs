//! Default assembly and reference-only bypass. Caller-provided reads belong
//! to the padded interval and keep ownership of both finalized read tracks.
use super::{
    finalize::finalizeRegionForSamples, prepareAssemblyReference, AssemblyRegionReads,
    FinalizationOptions,
};
use crate::{
    assembly_based_caller_argument_collection::AssemblyBasedCallerArgumentCollection,
    base_vertex::GraphContext,
    failure::{Failure, HtsResult},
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
    if opts.errorCorrectReads || opts.pileupErrorCorrectionLogOdds != f64::NEG_INFINITY {
        return Err(Failure(
            3,
            "Read error correction is not available for this assembly".into(),
        ));
    }
    if bypassAssembly {
        return Ok(assemblyEngine.generateEmptyLLocalAssemblyResult(region, reference));
    }
    assemblyEngine.runLocalAssembly(
        context,
        region,
        reference,
        header,
        argumentCollection.getDanglingEndSWParameters(),
        argumentCollection.getHaplotypeToReferenceSWParameters(),
    )
}
