//! Project a sample's read likelihoods onto the same reference as the assembly.
use super::haplotypeAlignmentTiebreakingPriority;
use crate::{
    alignment_utils::createReadAlignedToRefWithWorkspace,
    allele_likelihoods_native::{bestAllelesBreakingTiesWithPriorities, SampleEvidenceLikelihoods},
    failure::HtsResult,
    haplotype_native::Haplotype,
    likelihood_matrix::LikelihoodMatrix,
    queryname_sam::exception,
    simple_interval::SimpleInterval,
    smith_waterman::{Implementation, Parameters, Workspace},
    variant_walker_base_native::internal,
};
use ruhtsjdk::htsjdk::samtools::SAMRecord;

/// The outer index is the sample, and each key is the read's original
/// index in that sample. Filtered evidence has no entry. The input records
/// remain available until the entire realignment succeeds.
pub fn realignReadsToTheirBestHaplotype(
    haplotypes: &[Haplotype],
    originalReadLikelihoods: &[SampleEvidenceLikelihoods],
    reads: &[&[SAMRecord]],
    isNaturalLog: bool,
    refHaplotype: &Haplotype,
    paddedReferenceLoc: &SimpleInterval,
    readToHaplotypeSWParameters: Parameters,
) -> HtsResult<Vec<Vec<(usize, SAMRecord)>>> {
    realignRecordsToTheirBestHaplotype(
        haplotypes,
        originalReadLikelihoods,
        reads,
        isNaturalLog,
        refHaplotype,
        paddedReferenceLoc,
        readToHaplotypeSWParameters,
    )
}

pub(crate) fn realignRecordsToTheirBestHaplotype(
    haplotypes: &[Haplotype],
    originalReadLikelihoods: &[SampleEvidenceLikelihoods],
    reads: &[&[impl std::borrow::Borrow<SAMRecord>]],
    isNaturalLog: bool,
    refHaplotype: &Haplotype,
    paddedReferenceLoc: &SimpleInterval,
    readToHaplotypeSWParameters: Parameters,
) -> HtsResult<Vec<Vec<(usize, SAMRecord)>>> {
    realignRecordsToTheirBestHaplotypeWithAligner(
        haplotypes,
        originalReadLikelihoods,
        reads,
        isNaturalLog,
        refHaplotype,
        paddedReferenceLoc,
        readToHaplotypeSWParameters,
        Implementation::default(),
    )
}

#[allow(clippy::too_many_arguments)]
pub(crate) fn realignRecordsToTheirBestHaplotypeWithAligner(
    haplotypes: &[Haplotype],
    originalReadLikelihoods: &[SampleEvidenceLikelihoods],
    reads: &[&[impl std::borrow::Borrow<SAMRecord>]],
    isNaturalLog: bool,
    refHaplotype: &Haplotype,
    paddedReferenceLoc: &SimpleInterval,
    readToHaplotypeSWParameters: Parameters,
    smithWatermanImplementation: Implementation,
) -> HtsResult<Vec<Vec<(usize, SAMRecord)>>> {
    if reads.len() != originalReadLikelihoods.len() {
        return Err(internal("Read and likelihood sample counts differ"));
    }
    let priorities = haplotypes
        .iter()
        .map(haplotypeAlignmentTiebreakingPriority)
        .collect::<Vec<_>>();
    let mut workspace = Workspace::new(smithWatermanImplementation);
    let mut result = Vec::with_capacity(reads.len());
    for (sample, group) in originalReadLikelihoods.iter().zip(reads) {
        let width = i32::try_from(sample.evidence().len()).map_err(internal)?;
        let rows: Vec<_> = sample.rows().iter().map(Vec::as_slice).collect();
        let matrix = LikelihoodMatrix::new(&rows, width).map_err(internal)?;
        let bestAlleles = bestAllelesBreakingTiesWithPriorities(matrix, &priorities, isNaturalLog)?;
        let mut byRead = Vec::with_capacity(sample.evidence().len());
        for (&id, bestAllele) in sample.evidence().iter().zip(bestAlleles) {
            let originalRead = group
                .get(id)
                .ok_or_else(|| internal("Missing read for sample likelihood"))?;
            let bestHaplotype = bestAllele
                .allele
                .and_then(|index| haplotypes.get(index))
                .ok_or_else(|| {
                    exception("java.lang.IllegalArgumentException", "The input is null")
                })?;
            let realignedRead = createReadAlignedToRefWithWorkspace(
                originalRead.borrow(),
                bestHaplotype,
                refHaplotype,
                paddedReferenceLoc.getStart(),
                bestAllele.isInformative(),
                readToHaplotypeSWParameters,
                &mut workspace,
            )?;
            byRead.push((id, realignedRead));
        }
        result.push(byRead);
    }
    Ok(result)
}
