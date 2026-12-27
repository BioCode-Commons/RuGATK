//! Reference input to local assembly. The full padded reference and the
//! shorter reference haplotype have different origins in GATK.
use crate::{
    assembly_region::{getReference, referenceWindow},
    failure::HtsResult,
    haplotype_native::Haplotype,
    reference_confidence_model::native::ReferenceConfidenceModel,
    reference_context_native::ReferenceContext,
    simple_interval::SimpleInterval,
};

pub const REFERENCE_PADDING_FOR_ASSEMBLY: i32 = 500;

pub fn getPaddedReferenceLoc(
    paddedSpan: &SimpleInterval,
    referencePadding: i32,
    referenceReader: &ReferenceContext,
) -> HtsResult<SimpleInterval> {
    referenceWindow(referenceReader, referencePadding, paddedSpan)
}

pub fn createReferenceHaplotype(
    paddedSpan: &SimpleInterval,
    paddedReferenceLoc: &SimpleInterval,
    referenceReader: &mut ReferenceContext,
) -> HtsResult<Haplotype> {
    let bases = getReference(referenceReader, 0, paddedSpan)?;
    ReferenceConfidenceModel::createReferenceHaplotype(paddedSpan, &bases, paddedReferenceLoc)
}

pub struct AssemblyReference {
    pub fullReferenceWithPadding: Vec<u8>,
    pub paddedReferenceLoc: SimpleInterval,
    pub refHaplotype: Haplotype,
}

pub fn prepareAssemblyReference(
    paddedSpan: &SimpleInterval,
    referenceReader: &mut ReferenceContext,
) -> HtsResult<AssemblyReference> {
    let paddedReferenceLoc =
        getPaddedReferenceLoc(paddedSpan, REFERENCE_PADDING_FOR_ASSEMBLY, referenceReader)?;
    let fullReferenceWithPadding = referenceReader
        .getWindowBases(
            paddedReferenceLoc.getContig(),
            paddedReferenceLoc.getStart(),
            paddedReferenceLoc.getEnd(),
        )?
        .into_owned();
    // The reference reader already normalized this window. Reuse its
    // overlapping slice instead of querying and normalizing a second time.
    let start = paddedSpan.getStart() - paddedReferenceLoc.getStart();
    let refHaplotype = if start >= 0
        && paddedSpan.getEnd() <= paddedReferenceLoc.getEnd()
        && fullReferenceWithPadding.len() == paddedReferenceLoc.size() as usize
    {
        let start = start as usize;
        ReferenceConfidenceModel::createReferenceHaplotype(
            paddedSpan,
            &fullReferenceWithPadding[start..start + paddedSpan.size() as usize],
            &paddedReferenceLoc,
        )?
    } else {
        createReferenceHaplotype(paddedSpan, &paddedReferenceLoc, referenceReader)?
    };
    Ok(AssemblyReference {
        fullReferenceWithPadding,
        paddedReferenceLoc,
        refHaplotype,
    })
}
