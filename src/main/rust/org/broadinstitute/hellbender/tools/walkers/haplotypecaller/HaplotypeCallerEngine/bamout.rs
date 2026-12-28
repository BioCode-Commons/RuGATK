//! HaplotypeCallerEngine.callRegion, after genotyping and before GVCF output.
use crate::{
    allele_likelihoods_native::SampleEvidenceLikelihoods,
    called_haplotypes_native::MappedHaplotype,
    failure::{Failure, HtsResult},
    haplotype_bam_destination_native::HaplotypeReadSink,
    haplotype_bam_writer_native::HaplotypeBAMWriter,
    haplotype_native::Haplotype,
    simple_interval::SimpleInterval,
};
use ruhtsjdk::htsjdk::samtools::SAMRecord;
use rupicard_jdk::java::{
    lang::object::{JavaEq, JavaHash},
    util::hash_set::HashSet,
};
use std::borrow::Cow;

struct Key<'a>(&'a Haplotype);
impl JavaHash for Key<'_> {
    fn java_hash(&self) -> i32 {
        self.0.hashCode()
    }
}
impl JavaEq for Key<'_> {
    fn java_equals(&self, other: &Self) -> bool {
        std::ptr::eq(self.0, other.0) || self.0 == other.0
    }
}

fn unsupported(e: impl std::fmt::Display) -> Failure {
    Failure(69, format!("Haplotype HashSet: {e}"))
}

/// The second HashSet is built from the iteration order of the support set.
/// Java's collection constructor chooses capacity based on this list's size,
/// so merely appending the reference can yield different record names.
pub fn calledHaplotypeSet<'a>(
    calledHaplotypes: &[&'a Haplotype],
    referenceHaplotype: &'a Haplotype,
    disableOptimizations: bool,
) -> HtsResult<Vec<&'a Haplotype>> {
    collectCalledHaplotypes(
        calledHaplotypes.iter().copied(), referenceHaplotype, disableOptimizations,
    )
}

fn collectCalledHaplotypes<'a>(
    calledHaplotypes: impl ExactSizeIterator<Item = &'a Haplotype>,
    referenceHaplotype: &'a Haplotype,
    disableOptimizations: bool,
) -> HtsResult<Vec<&'a Haplotype>> {
    let mut set = HashSet::fromCollection(calledHaplotypes.map(Key)).map_err(unsupported)?;
    if disableOptimizations {
        set.add(Key(referenceHaplotype)).map_err(unsupported)?;
    }
    let ordered = set.iter().map_err(unsupported)?.map(|key| key.0).collect();
    Ok(ordered)
}

#[allow(clippy::too_many_arguments)]
pub fn writeBamOutput<D: HaplotypeReadSink>(
    writer: &mut HaplotypeBAMWriter<D>,
    haplotypes: &[&Haplotype],
    paddedReferenceLoc: &SimpleInterval,
    calledHaplotypes: &[&Haplotype],
    referenceHaplotype: &Haplotype,
    disableOptimizations: bool,
    subsettedReadLikelihoodsFinal: (&[SampleEvidenceLikelihoods], &[&[SAMRecord]]),
    regionForGenotyping: &SimpleInterval,
) -> HtsResult<()> {
    let called = calledHaplotypeSet(calledHaplotypes, referenceHaplotype, disableOptimizations)?;
    writer.writeReadsAlignedToHaplotypes(
        haplotypes,
        paddedReferenceLoc,
        haplotypes,
        &called,
        Some(subsettedReadLikelihoodsFinal),
        Some(regionForGenotyping),
    )
}

/// Read the genotyper's ordered support set directly. Keep the realigned
/// records in place for reference-confidence calculation after BAM output.
#[allow(clippy::too_many_arguments)]
pub fn writeBamOutputCow<D: HaplotypeReadSink>(
    writer: &mut HaplotypeBAMWriter<D>,
    haplotypes: &[Haplotype],
    paddedReferenceLoc: &SimpleInterval,
    calledHaplotypes: &[MappedHaplotype<'_>],
    referenceHaplotype: &Haplotype,
    disableOptimizations: bool,
    subsettedReadLikelihoodsFinal: (&[SampleEvidenceLikelihoods], &[Vec<Cow<'_, SAMRecord>>]),
    regionForGenotyping: &SimpleInterval,
) -> HtsResult<()> {
    let called = collectCalledHaplotypes(
        calledHaplotypes.iter().map(|h| h.haplotype), referenceHaplotype, disableOptimizations,
    )?;
    writer.writeReadsAlignedToHaplotypesCow(
        haplotypes,
        paddedReferenceLoc,
        &called,
        subsettedReadLikelihoodsFinal,
        regionForGenotyping,
    )
}

/// Only VCF mode can release active evidence immediately. GVCF and
/// BP_RESOLUTION still consume the same records in the confidence model.
#[allow(clippy::too_many_arguments)]
pub fn writeBamOutputForRegion<D: HaplotypeReadSink>(
    writer: &mut HaplotypeBAMWriter<D>,
    haplotypes: &[Haplotype],
    paddedReferenceLoc: &SimpleInterval,
    calledHaplotypes: &[MappedHaplotype<'_>],
    referenceHaplotype: &Haplotype,
    disableOptimizations: bool,
    subsettedReadLikelihoodsFinal: (&[SampleEvidenceLikelihoods], &mut [Vec<Cow<'_, SAMRecord>>]),
    regionForGenotyping: &SimpleInterval,
    emitReferenceConfidence: bool,
) -> HtsResult<()> {
    let (samples, records) = subsettedReadLikelihoodsFinal;
    if emitReferenceConfidence {
        return writeBamOutputCow(
            writer, haplotypes, paddedReferenceLoc, calledHaplotypes, referenceHaplotype,
            disableOptimizations, (samples, records), regionForGenotyping,
        );
    }
    let called = collectCalledHaplotypes(
        calledHaplotypes.iter().map(|h| h.haplotype), referenceHaplotype, disableOptimizations,
    )?;
    writer.writeAndReleaseReadsAlignedToHaplotypes(
        haplotypes, paddedReferenceLoc, &called, (samples, records), regionForGenotyping,
    )
}
